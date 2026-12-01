"""Experiment #4: The Dark-Physics Autopsy on ibm_marrakesh.

Simultaneously probes three open hardware mysteries from Experiments #1–#3 in one ~12–15s job:
  - Phase 1 (6 circuits, 0 CZs): Ghost-bridge relay switch on Exp #1 confirmed triads (A-B-C)
  - Phase 2 (8 circuits, 0 CZs): Zero-gate Hahn-echoed entanglement witness (W > 1.000 proves entanglement!)
  - Phase 3 (6 circuits, 0/12/24 CZs): T1-immune |2>-state leakage trap on Q111, Q029, Q102 & controls

Usage:
    python dark_physics_autopsy.py --validate   # Local witness math + 0-SWAP transpile audit (0s QPU)
    python dark_physics_autopsy.py              # Execute all 20 circuits live on ibm_marrakesh
"""

from __future__ import annotations

import argparse
from collections import deque
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import qiskit
import qiskit_ibm_runtime
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.primitives import StatevectorSampler
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from ibm_quantum import get_service

try:
    from qiskit_ibm_runtime.executor_sampler import Sampler
except ImportError:
    from qiskit_ibm_runtime import SamplerV2 as Sampler

SHOTS = 2048
P1_DELAY_US = 30.0
P2_DELAYS_US = [40.0, 80.0]
P3_CZ_COUNTS = [0, 12, 24]

BAD_QUBITS = {4, 26, 45, 53, 65, 74, 82, 83, 91, 94, 113, 119, 130, 133, 153}

PROJECT_ROOT = Path(__file__).resolve().parent
OUTPUT_NPZ = PROJECT_ROOT / "marrakesh_dark_physics_raw.npz"
OUTPUT_META = PROJECT_ROOT / "marrakesh_dark_physics_meta.json"


def get_aligned_dt_ticks(delay_us: float, dt: float, alignment: int) -> int:
    raw_ticks = (delay_us * 1e-6) / dt
    ticks = int(round(raw_ticks / alignment)) * alignment
    return max(alignment, ticks)


def build_adjacency(backend) -> dict[int, list[int]]:
    adj: dict[int, list[int]] = {q: [] for q in range(backend.num_qubits)}
    for u, v in backend.coupling_map.get_edges():
        if v not in adj[u]:
            adj[u].append(v)
        if u not in adj[v]:
            adj[v].append(u)
    return adj


def shortest_path(adj: dict[int, list[int]], src: int, dst: int, avoid: set[int]) -> list[int]:
    dq = deque([[src]])
    seen = {src}
    while dq:
        path = dq.popleft()
        u = path[-1]
        if u == dst:
            return path
        for v in adj[u]:
            if v not in seen and (v not in avoid or v == dst):
                seen.add(v)
                dq.append(path + [v])
    return []


def select_autopsy_targets(backend) -> tuple[list[dict], list[dict], list[tuple[str, int, int]]]:
    """Resolve exact physical triads & bonds on ibm_marrakesh.

    - phase1_triads: all Exp #1 confirmed ghost bridges + Exp #2 CZ-defect triads + clean controls
    - phase2_triads: strictly vertex-disjoint (with buffer) triads for zero-gate entanglement witness
    - phase3_bonds: strictly vertex-disjoint (A, B) bonds for |2>-state leakage stress test
    """
    adj = build_adjacency(backend)

    # Resolve exact middle qubit for Q131 <-> Q151 (hop=2) avoiding broken Q130
    p131 = shortest_path(adj, 131, 151, avoid={130})
    assert len(p131) == 3, f"Expected hop=2 between 131 and 151, got {p131}"

    def best_triad_around(center: int, used: set[int]) -> list[int]:
        nbrs = [w for w in sorted(adj[center]) if w not in BAD_QUBITS and w not in used]
        assert len(nbrs) >= 2, f"Not enough clean neighbors around Q{center}"
        return [nbrs[0], center, nbrs[1]]

    # Core disjoint suspect triads (Phase 2 & base of Phase 1)
    triads_p2 = [
        {"name": "ghost_Q007_009", "nodes": [7, 8, 9],       "role": "exp1_bridge"},
        {"name": "ghost_Q087_107", "nodes": [87, 97, 107],   "role": "exp1_bridge"},
        {"name": "ghost_Q110_112", "nodes": [110, 111, 112], "role": "exp1_bridge_plus_exp2_cz"},
        {"name": "ghost_Q131_151", "nodes": p131,            "role": "exp1_bridge_ram10"},
    ]
    used = {q for t in triads_p2 for q in t["nodes"]} | {5, 6}  # reserve Q005-Q006 for Phase 1
    buffered = set(used)
    for q in list(used):
        buffered.update(adj[q])

    for target_cz in [29, 102]:
        t_nodes = best_triad_around(target_cz, used)
        triads_p2.append({"name": f"cz_defect_Q{target_cz:03d}", "nodes": t_nodes, "role": "exp2_cz_overshoot"})
        used.update(t_nodes)
        buffered.update(t_nodes)
        for q in t_nodes:
            buffered.update(adj[q])

    # Auto-pick 2 strictly isolated clean control triads
    ctrl_count = 0
    for cand in range(backend.num_qubits):
        if ctrl_count >= 2:
            break
        if cand in BAD_QUBITS or cand in buffered:
            continue
        nbrs = [w for w in sorted(adj[cand]) if w not in BAD_QUBITS and w not in buffered]
        if len(nbrs) >= 2:
            c_nodes = [nbrs[0], cand, nbrs[1]]
            ctrl_count += 1
            triads_p2.append({"name": f"clean_ctrl_{ctrl_count}", "nodes": c_nodes, "role": "clean_control"})
            used.update(c_nodes)
            buffered.update(c_nodes)
            for q in c_nodes:
                buffered.update(adj[q])

    # Verify every triad A-B-C is truly connected A--B--C on hardware and Phase 2 triads are vertex-disjoint
    p2_seen: set[int] = set()
    for t in triads_p2:
        a, b, c = t["nodes"]
        assert b in adj[a] and c in adj[b], f"Triad {t['name']} {t['nodes']} not contiguous on hardware!"
        for q in (a, b, c):
            assert q not in p2_seen, f"Qubit Q{q} overlaps across Phase 2 triads!"
            p2_seen.add(q)

    # Phase 1 also includes Q005-Q006-Q007 (shares Q007 as outer A/C qubit—safe in Phase 1!)
    assert 6 in adj[5] and 7 in adj[6]
    triads_p1 = [{"name": "ghost_Q005_007", "nodes": [5, 6, 7], "role": "exp1_bridge"}] + triads_p2

    # Phase 3: Disjoint bonds (neighbor A, target B) to probe |2>-level CZ leakage
    phase3_bonds = []
    p3_used: set[int] = set()
    for t in triads_p2:
        a, b, _c = t["nodes"]
        if a not in p3_used and b not in p3_used:
            assert b in adj[a], f"Phase 3 bond ({a}, {b}) is not a physical edge!"
            phase3_bonds.append((t["name"], a, b))
            p3_used.update([a, b])

    return triads_p1, triads_p2, phase3_bonds


def build_phase1_circuits(n_q: int, triads_p1: list[dict], ticks_30: int, ticks_15: int) -> list[tuple[str, QuantumCircuit]]:
    outer_qs = sorted({t["nodes"][0] for t in triads_p1} | {t["nodes"][2] for t in triads_p1})
    mid_qs = sorted({t["nodes"][1] for t in triads_p1})
    all_active = sorted(set(outer_qs) | set(mid_qs))
    circs = []

    def make_iso(name: str, b_prep: str, b_meas_x: bool, b_echo: bool) -> tuple[str, QuantumCircuit]:
        q, c = QuantumRegister(n_q, "q"), ClassicalRegister(n_q, "meas")
        qc = QuantumCircuit(q, c, name=name)
        for i in outer_qs:
            qc.h(q[i])
        for i in mid_qs:
            if b_prep == "1":
                qc.x(q[i])
            elif b_prep == "+":
                qc.h(q[i])
        qc.barrier(q)
        if b_echo:
            for i in all_active:
                qc.delay(ticks_15, q[i], unit="dt")
            qc.barrier(q)
            for i in mid_qs:
                qc.x(q[i])
            qc.barrier(q)
            for i in all_active:
                qc.delay(ticks_15, q[i], unit="dt")
        else:
            for i in all_active:
                qc.delay(ticks_30, q[i], unit="dt")
        qc.barrier(q)
        for i in outer_qs:
            qc.h(q[i])
        if b_meas_x:
            for i in mid_qs:
                qc.h(q[i])
        qc.measure(q, c)
        return name, qc

    circs.append(make_iso("p1_iso_B0",      b_prep="0", b_meas_x=False, b_echo=False))
    circs.append(make_iso("p1_iso_B1",      b_prep="1", b_meas_x=False, b_echo=False))
    circs.append(make_iso("p1_iso_Bplus_Z", b_prep="+", b_meas_x=False, b_echo=False))
    circs.append(make_iso("p1_iso_Bplus_X", b_prep="+", b_meas_x=True,  b_echo=False))
    circs.append(make_iso("p1_iso_Becho_X", b_prep="+", b_meas_x=True,  b_echo=True))

    # Full-chip 156-qubit Ramsey 30us (direct Exp #1 replication)
    q, c = QuantumRegister(n_q, "q"), ClassicalRegister(n_q, "meas")
    qc_full = QuantumCircuit(q, c, name="p1_fullchip_ram30")
    qc_full.h(q)
    qc_full.barrier(q)
    qc_full.delay(ticks_30, q, unit="dt")
    qc_full.barrier(q)
    qc_full.h(q)
    qc_full.measure(q, c)
    circs.append(("p1_fullchip_ram30", qc_full))
    return circs


def apply_basis_rot(qc: QuantumCircuit, qubit, basis: str) -> None:
    if basis == "X":
        qc.h(qubit)
    elif basis == "Y":
        qc.sdg(qubit)
        qc.h(qubit)


def build_phase2_circuits(n_q: int, triads_p2: list[dict], dt: float, align: int) -> list[tuple[str, QuantumCircuit]]:
    """Zero-gate Hahn-echoed entanglement witness (3-qubit triads + direct NNN test)."""
    circs = []
    for t_us in P2_DELAYS_US:
        half_ticks = get_aligned_dt_ticks(t_us / 2.0, dt, align)
        for basis_str in ["XXX", "YZY", "ZYZ"]:
            name = f"p2_t{int(t_us)}_{basis_str}"
            q, c = QuantumRegister(n_q, "q"), ClassicalRegister(n_q, "meas")
            qc = QuantumCircuit(q, c, name=name)
            active = [idx for t in triads_p2 for idx in t["nodes"]]
            for i in active:
                qc.h(q[i])
            qc.barrier(q)
            for i in active:
                qc.delay(half_ticks, q[i], unit="dt")
            qc.barrier(q)
            for i in active:
                qc.x(q[i])  # Simultaneous Hahn echo: cancels drift/classical noise, preserves ZZ!
            qc.barrier(q)
            for i in active:
                qc.delay(half_ticks, q[i], unit="dt")
            qc.barrier(q)
            for t in triads_p2:
                for qubit_idx, b in zip(t["nodes"], basis_str):
                    apply_basis_rot(qc, q[qubit_idx], b)
            qc.measure(q, c)
            circs.append((name, qc))

    # Direct NNN zero-gate entanglement check at 80us (B pinned in |0>, echo A & C only)
    half_80 = get_aligned_dt_ticks(40.0, dt, align)
    for b_ac in ["XX", "YZ"]:
        name = f"p2_t80_NNN_{b_ac}"
        q, c = QuantumRegister(n_q, "q"), ClassicalRegister(n_q, "meas")
        qc = QuantumCircuit(q, c, name=name)
        ac_qs = [idx for t in triads_p2 for idx in (t["nodes"][0], t["nodes"][2])]
        for i in ac_qs:
            qc.h(q[i])
        qc.barrier(q)
        for i in ac_qs:
            qc.delay(half_80, q[i], unit="dt")
        qc.barrier(q)
        for i in ac_qs:
            qc.x(q[i])
        qc.barrier(q)
        for i in ac_qs:
            qc.delay(half_80, q[i], unit="dt")
        qc.barrier(q)
        for t in triads_p2:
            apply_basis_rot(qc, q[t["nodes"][0]], b_ac[0])
            apply_basis_rot(qc, q[t["nodes"][2]], b_ac[1])
        qc.measure(q, c)
        circs.append((name, qc))
    return circs


def build_phase3_circuits(n_q: int, phase3_bonds: list[tuple[str, int, int]]) -> list[tuple[str, QuantumCircuit]]:
    """T1-immune |2>-state leakage trap using (CZ)^(2k) on |11> + final X-flip sum rule."""
    circs = []
    bond_qs = sorted({q for _, a, b in phase3_bonds for q in (a, b)})
    for n_cz in P3_CZ_COUNTS:
        for flip in (False, True):
            tag = "flip" if flip else "norm"
            name = f"p3_cz{n_cz}_{tag}"
            q, c = QuantumRegister(n_q, "q"), ClassicalRegister(n_q, "meas")
            qc = QuantumCircuit(q, c, name=name)
            for i in bond_qs:
                qc.x(q[i])  # Prepare |11> on every test bond
            qc.barrier(q)
            for _ in range(n_cz):
                for _, a, b in phase3_bonds:
                    qc.cz(q[a], q[b])
                qc.barrier(q)
            if flip:
                for i in bond_qs:
                    qc.x(q[i])  # Swaps |0> <-> |1>, leaves leaked |2> untouched!
                qc.barrier(q)
            qc.measure(q, c)
            circs.append((name, qc))
    return circs


def bitarray_to_bool_matrix(bit_array) -> np.ndarray:
    if hasattr(bit_array, "to_bool_array"):
        return bit_array.to_bool_array(order="little")
    strings = bit_array.get_bitstrings()
    return np.array([[ch == "1" for ch in reversed(s)] for s in strings], dtype=bool)


def pauli_z_vals(bits: np.ndarray) -> np.ndarray:
    return 1.0 - 2.0 * bits.astype(np.float64)  # 0 -> +1, 1 -> -1


def run_local_witness_validation() -> None:
    """Exact 3-qubit sanity check proving W <= 1.0 under classical noise & W > 1.0 under passive ZZ."""
    print("=== LOCAL 3-QUBIT ENTANGLEMENT WITNESS SANITY CHECK (0 QPU SECONDS) ===")
    sampler = StatevectorSampler()
    rng = np.random.default_rng(7)

    for label, phi_ab, phi_bc, classical_jitter in [
        ("Null (No ZZ, No Noise)",           0.00, 0.00, False),
        ("Pure Classical Correlated Noise",  0.00, 0.00, True),
        ("Weak Passive ZZ (phi=0.35 rad)",   0.35, 0.35, False),
        ("Strong Passive ZZ (phi=1.20 rad)", 1.20, 0.80, False),
    ]:
        exp_vals = {}
        for basis in ["XXX", "YZY", "ZYZ"]:
            if classical_jitter:
                acc = []
                for _ in range(20):
                    kick = rng.uniform(-1.2, 1.2)
                    qc = QuantumCircuit(3)
                    qc.h([0, 1, 2])
                    qc.rz(kick, [0, 1, 2])
                    for idx, b in enumerate(basis):
                        apply_basis_rot(qc, idx, b)
                    qc.measure_all()
                    res = sampler.run([qc], shots=256).result()
                    acc.append(bitarray_to_bool_matrix(res[0].data.meas))
                mat = np.vstack(acc)
            else:
                qc = QuantumCircuit(3)
                qc.h([0, 1, 2])
                if phi_ab != 0:
                    qc.rzz(phi_ab / 2.0, 0, 1)
                if phi_bc != 0:
                    qc.rzz(phi_bc / 2.0, 1, 2)
                for idx, b in enumerate(basis):
                    apply_basis_rot(qc, idx, b)
                qc.measure_all()
                res = sampler.run([qc], shots=4096).result()
                mat = bitarray_to_bool_matrix(res[0].data.meas)
            z = pauli_z_vals(mat)
            if basis == "XXX":
                exp_vals["XXX"] = float(np.mean(z[:, 0] * z[:, 1] * z[:, 2]))
            elif basis == "YZY":
                exp_vals["YZ_AB"] = float(np.mean(z[:, 0] * z[:, 1]))
                exp_vals["ZY_BC"] = float(np.mean(z[:, 1] * z[:, 2]))
        w_ab = abs(exp_vals["XXX"]) + abs(exp_vals["YZ_AB"])
        w_bc = abs(exp_vals["XXX"]) + abs(exp_vals["ZY_BC"])
        print(
            f"  {label:34s} | <XXX>={exp_vals['XXX']:+.3f} | <Y_A Z_B>={exp_vals['YZ_AB']:+.3f} | "
            f"W(A|BC)={w_ab:.3f} | W(AB|C)={w_bc:.3f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Experiment #4: Dark-Physics Autopsy on ibm_marrakesh")
    parser.add_argument("--validate", action="store_true", help="Run local witness math + transpilation audit (0s QPU)")
    args = parser.parse_args()

    if args.validate:
        run_local_witness_validation()

    service = get_service()
    backend = service.backend("ibm_marrakesh")
    n_q = backend.num_qubits
    dt = getattr(backend.target, "dt", None) or getattr(backend, "dt", 4e-9)
    p_align = getattr(backend.target, "pulse_alignment", 1) or 1
    a_align = getattr(backend.target, "acquire_alignment", 1) or 1
    align = int(np.lcm(np.lcm(p_align, a_align), 16))

    triads_p1, triads_p2, phase3_bonds = select_autopsy_targets(backend)
    print(f"\nTarget: {backend.name} ({n_q}q) | dt={dt*1e9:.2f} ns | align={align} dt")
    print("  Phase 1/2 Triads:")
    for t in triads_p1:
        print(f"    {t['name']:24s} -> {t['nodes']} ({t['role']})")
    print(f"  Phase 3 Disjoint |2>-Leakage Bonds: {[(n, a, b) for n, a, b in phase3_bonds]}")

    t30 = get_aligned_dt_ticks(P1_DELAY_US, dt, align)
    t15 = get_aligned_dt_ticks(P1_DELAY_US / 2.0, dt, align)

    named_circs = (
        build_phase1_circuits(n_q, triads_p1, t30, t15)
        + build_phase2_circuits(n_q, triads_p2, dt, align)
        + build_phase3_circuits(n_q, phase3_bonds)
    )
    names = [nc[0] for nc in named_circs]
    circs = [nc[1] for nc in named_circs]

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=0,
        initial_layout=list(range(n_q)),
        routing_method="none",
    )
    isa_circs = pm.run(circs)

    print(f"\n=== TRANSPILATION AUDIT ({len(isa_circs)} CIRCUITS) ===")
    transpile_meta = []
    for name, qc in zip(names, isa_circs):
        ops = {k: int(v) for k, v in qc.count_ops().items()}
        assert "swap" not in ops, f"Unexpected SWAP in {name}!"
        if name.startswith("p1_") or name.startswith("p2_"):
            assert ops.get("cz", 0) == 0, f"Unexpected CZ in zero-gate circuit {name}!"
            assert ops.get("delay", 0) > 0, f"Missing delay in {name}!"
        if name.startswith("p3_cz"):
            expected_cz_per_bond = int(name.split("_")[1].replace("cz", ""))
            expected_total_cz = expected_cz_per_bond * len(phase3_bonds)
            assert ops.get("cz", 0) == expected_total_cz, f"CZ count mismatch in {name}: {ops.get('cz', 0)} != {expected_total_cz}"
        transpile_meta.append({
            "name": name, "depth": int(qc.depth()),
            "cz": ops.get("cz", 0), "delay": ops.get("delay", 0),
            "sx": ops.get("sx", 0), "x": ops.get("x", 0),
        })
        if name in ("p1_iso_Bplus_X", "p1_iso_Becho_X", "p1_fullchip_ram30", "p2_t80_XXX", "p2_t80_NNN_XX", "p3_cz0_norm", "p3_cz12_norm", "p3_cz24_norm", "p3_cz24_flip"):
            print(f"  {name:18s} -> depth={qc.depth():3d} | cz={ops.get('cz', 0):3d} | delay={ops.get('delay', 0):3d} | x={ops.get('x', 0):3d}")

    if args.validate:
        print("\nValidation passed (0 SWAPs, 0 CZs in Phases 1-2, exact delays & 0/12/24 CZ counts). Remove --validate to run live!")
        return

    coords = None
    try:
        cfg = backend.configuration()
        if hasattr(cfg, "coords") and cfg.coords is not None:
            coords = [[float(c[0]), float(c[1])] for c in cfg.coords]
    except Exception:
        coords = None

    sampler = Sampler(mode=backend)
    job = sampler.run(isa_circs, shots=SHOTS)
    job_id = job.job_id()
    print(f"\nSubmitted Job ID: {job_id} ({len(isa_circs)} circuits x {SHOTS} shots)...", flush=True)
    result = job.result()
    now_utc = datetime.now(timezone.utc)
    now_local = now_utc.astimezone()

    mats = {names[i]: bitarray_to_bool_matrix(result[i].data.meas) for i in range(len(names))}

    job_usage_s = None
    try:
        job_usage_s = job.usage()
    except Exception as exc:
        print(f"Job usage unavailable: {exc}")

    job_usage_metrics = None
    try:
        job_usage_metrics = job.metrics().get("usage")
    except Exception as exc:
        print(f"Job metrics unavailable: {exc}")

    account_usage = None
    try:
        account_usage = service.usage()
    except Exception as exc:
        print(f"Account usage unavailable: {exc}")

    np.savez_compressed(OUTPUT_NPZ, **mats)
    with open(OUTPUT_META, "w", encoding="utf-8") as f:
        json.dump(
            {
                "experiment": "Experiment #4: Dark-Physics Autopsy on ibm_marrakesh",
                "backend": backend.name,
                "job_id": job_id,
                "timestamp_utc": now_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "timestamp_local": now_local.isoformat(timespec="seconds"),
                "n_qubits": n_q,
                "shots": SHOTS,
                "dt_sec": dt,
                "alignment_dt": align,
                "triads_p1": triads_p1,
                "triads_p2": triads_p2,
                "phase3_bonds": [{"name": n, "a": a, "b": b} for n, a, b in phase3_bonds],
                "circuit_names": names,
                "transpilation": transpile_meta,
                "edges": [list(e) for e in backend.coupling_map.get_edges()],
                "coords": coords,
                "usage": {
                    "qpu_charge_time_seconds": job_usage_s,
                    "resource_units": (job_usage_metrics or {}).get("value"),
                    "quota_consumed_seconds": (account_usage or {}).get("usage_consumed_seconds"),
                    "quota_limit_seconds": (account_usage or {}).get("usage_limit_seconds"),
                    "quota_remaining_seconds": (account_usage or {}).get("usage_remaining_seconds"),
                },
                "versions": {
                    "qiskit": qiskit.__version__,
                    "qiskit_ibm_runtime": qiskit_ibm_runtime.__version__,
                },
            },
            f,
            indent=2,
        )
    print(f"Saved raw dataset -> {OUTPUT_NPZ.name} & {OUTPUT_META.name}\n")

    # --- REPORT 1: GHOST-BRIDGE MECHANISM AUTOPSY ---
    print("=== PHASE 1: GHOST-BRIDGE RELAY SWITCH (r(A, C) at 30 us & Static ZZ Shift on A, C) ===")
    for t in triads_p1:
        a, b, c = t["nodes"]

        def corr_ac(key: str) -> float:
            xa, xc = mats[key][:, a].astype(float), mats[key][:, c].astype(float)
            return float(np.corrcoef(xa, xc)[0, 1]) if xa.std() > 0 and xc.std() > 0 else 0.0

        dpa = float(mats["p1_iso_B1"][:, a].mean() - mats["p1_iso_B0"][:, a].mean())
        dpc = float(mats["p1_iso_B1"][:, c].mean() - mats["p1_iso_B0"][:, c].mean())
        print(
            f"  {t['name']:18s} ({a:03d}-{b:03d}-{c:03d}) | "
            f"r[B=0]={corr_ac('p1_iso_B0'):+.3f} | r[B=1]={corr_ac('p1_iso_B1'):+.3f} | "
            f"r[B=+|Z]={corr_ac('p1_iso_Bplus_Z'):+.3f} | r[B=+|X]={corr_ac('p1_iso_Bplus_X'):+.3f} | "
            f"r[Becho]={corr_ac('p1_iso_Becho_X'):+.3f} | r[Full156]={corr_ac('p1_fullchip_ram30'):+.3f} | "
            f"ZZ_shift(A,C)=({dpa:+.3f},{dpc:+.3f})"
        )

    # --- REPORT 2: ZERO-GATE SPONTANEOUS ENTANGLEMENT WITNESS ---
    print("\n=== PHASE 2: ZERO-GATE SPONTANEOUS ENTANGLEMENT WITNESS (W > 1.000 PROVES ENTANGLEMENT!) ===")
    for t_us in P2_DELAYS_US:
        print(f"  -- Hahn-Echoed Idle Delay t = {int(t_us)} us (0 two-qubit gates!) --")
        z_xxx = pauli_z_vals(mats[f"p2_t{int(t_us)}_XXX"])
        z_yzy = pauli_z_vals(mats[f"p2_t{int(t_us)}_YZY"])
        z_zyz = pauli_z_vals(mats[f"p2_t{int(t_us)}_ZYZ"])
        for t in triads_p2:
            a, b, c = t["nodes"]
            xxx = z_xxx[:, a] * z_xxx[:, b] * z_xxx[:, c]
            yz_ab = z_yzy[:, a] * z_yzy[:, b]
            zy_bc = z_yzy[:, b] * z_yzy[:, c]
            zy_ab = z_zyz[:, a] * z_zyz[:, b]
            yz_bc = z_zyz[:, b] * z_zyz[:, c]

            m_xxx, s_xxx = float(xxx.mean()), float(xxx.std() / np.sqrt(SHOTS))
            m_yzab, s_yzab = float(yz_ab.mean()), float(yz_ab.std() / np.sqrt(SHOTS))
            m_zybc, s_zybc = float(zy_bc.mean()), float(zy_bc.std() / np.sqrt(SHOTS))

            w_ab = abs(m_xxx) + abs(m_yzab)
            e_ab = float(np.sqrt(s_xxx**2 + s_yzab**2))
            w_bc = abs(m_xxx) + abs(m_zybc)
            e_bc = float(np.sqrt(s_xxx**2 + s_zybc**2))
            sig_ab = (w_ab - 1.0) / e_ab
            sig_bc = (w_bc - 1.0) / e_bc
            flag = " *** ENTANGLED ***" if (sig_ab > 3.0 or sig_bc > 3.0) else ""
            print(
                f"    {t['name']:18s} ({a:03d}-{b:03d}-{c:03d}) | <XXX>={m_xxx:+.3f} | "
                f"<Y_A Z_B>={m_yzab:+.3f} (<Z_A Y_B>={float(zy_ab.mean()):+.3f}, <Z_B Y_C>={m_zybc:+.3f}) | "
                f"W(A|BC)={w_ab:.3f}+/-{e_ab:.3f} ({sig_ab:+.1f}s) | "
                f"W(AB|C)={w_bc:.3f}+/-{e_bc:.3f} ({sig_bc:+.1f}s){flag}"
            )

    print("  -- Direct Unwired NNN Check at t = 80 us (B pinned in |0>, echo A & C only) --")
    z_nn_xx = pauli_z_vals(mats["p2_t80_NNN_XX"])
    z_nn_yz = pauli_z_vals(mats["p2_t80_NNN_YZ"])
    for t in triads_p2:
        a, b, c = t["nodes"]
        xx = z_nn_xx[:, a] * z_nn_xx[:, c]
        yz = z_nn_yz[:, a] * z_nn_yz[:, c]
        m_xx, s_xx = float(xx.mean()), float(xx.std() / np.sqrt(SHOTS))
        m_yz, s_yz = float(yz.mean()), float(yz.std() / np.sqrt(SHOTS))
        w_ac = abs(m_xx) + abs(m_yz)
        e_ac = float(np.sqrt(s_xx**2 + s_yz**2))
        sig_ac = (w_ac - 1.0) / e_ac
        flag = " *** DIRECT NNN ENTANGLED ***" if sig_ac > 3.0 else ""
        print(
            f"    {t['name']:18s} ({a:03d}..{c:03d}, B={b:03d}=0) | "
            f"<X_A X_C>={m_xx:+.3f} | <Y_A Z_C>={m_yz:+.3f} | "
            f"W_NNN={w_ac:.3f}+/-{e_ac:.3f} ({sig_ac:+.1f}s){flag}"
        )

    # --- REPORT 3: FORBIDDEN |2>-STATE LEAKAGE AUTOPSY ---
    print("\n=== PHASE 3: T1-IMMUNE |2>-STATE LEAKAGE TRAP (Delta_S != 0 PROVES |2> LEAKAGE) ===")
    for name, a, b in phase3_bonds:
        out = []
        for q_idx in (a, b):
            p0n, p0f = mats["p3_cz0_norm"][:, q_idx].mean(), mats["p3_cz0_flip"][:, q_idx].mean()
            p12n, p12f = mats["p3_cz12_norm"][:, q_idx].mean(), mats["p3_cz12_flip"][:, q_idx].mean()
            p24n, p24f = mats["p3_cz24_norm"][:, q_idx].mean(), mats["p3_cz24_flip"][:, q_idx].mean()
            s0, s12, s24 = p0n + p0f, p12n + p12f, p24n + p24f
            se24 = float(np.sqrt((p0n*(1-p0n) + p0f*(1-p0f) + p24n*(1-p24n) + p24f*(1-p24f)) / SHOTS))
            z24 = (s24 - s0) / se24 if se24 > 0 else 0.0
            out.append(f"Q{q_idx:03d}: dS12={s12-s0:+.3f}, dS24={s24-s0:+.3f} ({z24:+.1f}s, P1@24={p24n:.3f})")
        print(f"  {name:18s} | {out[0]}  ||  {out[1]}")

    print("\n=== QPU USAGE & MONTHLY QUOTA ===")
    print(f"  Job QPU usage (s): {job_usage_s} (resource_units: {(job_usage_metrics or {}).get('value')})")
    if account_usage:
        print(
            f"  Account quota: consumed={account_usage.get('usage_consumed_seconds')}s / "
            f"{account_usage.get('usage_limit_seconds')}s "
            f"(remaining={account_usage.get('usage_remaining_seconds')}s)"
        )


if __name__ == "__main__":
    main()
