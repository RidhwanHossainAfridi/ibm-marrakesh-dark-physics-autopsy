"""Experiment #4B / Moonshot: Zero-Gate XY8 CHSH Bell Inequality & Bell Fidelity Test on ibm_marrakesh.

Tests whether spontaneous parasitic ZZ coupling alone (0 CZ gates, 0 SWAPs) protected by
symmetric XY8 dynamical decoupling (which commutes 100% with Z_A Z_B) can breach the
classical CHSH Bell inequality |S| > 2.000 and/or maximize zero-gate Bell-state fidelity F_Bell
on the top 4 strictly isolated, buffer-separated physical couplers from our 176-coupler census:
  - Q002-Q003 (#1 single-echo/CPMG candidate, cal_T2 = 363/274 us)
  - Q005-Q006 (#2 cleanest CPMG candidate, live_T1 = 260/361 us, 0.3-0.4% RO, zero TLS)
  - Q106-Q107 (#4 candidate, max 30us Ramsey xi = 7.73 kHz)
  - Q111-Q112 (Exp #4 4.06 kHz ground-truth benchmark to measure exact XY8 vs. Hahn-echo gain)

Usage:
    python zero_gate_chsh_moonshot.py --validate   # Local Y-Z CHSH + XY8 check & 0-CZ audit (0s QPU)
    python zero_gate_chsh_moonshot.py              # Execute all 10 circuits live on ibm_marrakesh
"""

from __future__ import annotations

import argparse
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

SHOTS = 4096
DELAYS_US = [76.0, 100.0]

# Strictly vertex- and edge-disjoint pairs (idle |0> buffers between every pair)
TARGET_PAIRS = [
    ("rank1_Q002_Q003", 2, 3),
    ("rank2_Q005_Q006", 5, 6),
    ("rank4_Q106_Q107", 106, 107),
    ("exp4_Q111_Q112",  111, 112),
]

XY8_SEQ = ["X", "Y", "X", "Y", "Y", "X", "Y", "X"]
PROJECT_ROOT = Path(__file__).resolve().parent
OUTPUT_NPZ = PROJECT_ROOT / "marrakesh_zero_gate_chsh_raw.npz"
OUTPUT_META = PROJECT_ROOT / "marrakesh_zero_gate_chsh_meta.json"


def aligned_half_tau_ticks(total_delay_us: float, dt: float, align: int) -> int:
    """Returns hardware-aligned half-spacing ticks so total delay = 16 * half_ticks * dt."""
    target_half = (total_delay_us * 1e-6) / (16.0 * dt)
    ticks = int(round(target_half / align)) * align
    return max(align, ticks)


def apply_xy8_pulse(qc: QuantumCircuit, qubit, axis: str) -> None:
    if axis == "X":
        qc.x(qubit)
    else:  # Rz(+pi/2) X Rz(-pi/2) = +Y (1 native X pulse + virtual Rz)
        qc.rz(-np.pi / 2, qubit)
        qc.x(qubit)
        qc.rz(np.pi / 2, qubit)


def apply_chsh_basis(qc: QuantumCircuit, qa, qb, setting: str) -> None:
    """Y-Z plane CHSH bases matching passive ZZ Bell state e^{-i(theta/2) Z_A Z_B}|++>:
      A0 = Y_A,  A1 = Z_A,  B0 = (Z_B + Y_B)/sqrt(2),  B1 = (Z_B - Y_B)/sqrt(2)
    """
    if setting == "XX":
        qc.h(qa)
        qc.h(qb)
        return
    if setting.startswith("A0"):
        qc.rx(np.pi / 2, qa)     # Measures +Y_A
    # A1 measures +Z_A (no rotation)
    if setting.endswith("B0"):
        qc.rx(np.pi / 4, qb)     # Measures (Z_B + Y_B)/sqrt(2)
    else:
        qc.rx(-np.pi / 4, qb)    # Measures (Z_B - Y_B)/sqrt(2)


def build_xy8_chsh_circuit(
    n_q: int,
    pairs: list[tuple[str, int, int]],
    half_ticks: int,
    setting: str,
    name: str,
) -> QuantumCircuit:
    q = QuantumRegister(n_q, "q")
    c = ClassicalRegister(n_q, "meas")
    qc = QuantumCircuit(q, c, name=name)

    active = [idx for _, a, b in pairs for idx in (a, b)]
    for i in active:
        qc.h(q[i])
    qc.barrier(q)

    # Symmetric XY8 dynamical decoupling: (half_tau - P - half_tau) x 8 = 16 * half_tau
    for p_idx, axis in enumerate(XY8_SEQ):
        wait = half_ticks if p_idx == 0 else 2 * half_ticks
        for i in active:
            qc.delay(wait, q[i], unit="dt")
        qc.barrier(q)
        for i in active:
            apply_xy8_pulse(qc, q[i], axis)
        qc.barrier(q)
    for i in active:
        qc.delay(half_ticks, q[i], unit="dt")
    qc.barrier(q)

    for _, a, b in pairs:
        apply_chsh_basis(qc, q[a], q[b], setting)
    qc.measure(q, c)
    return qc


def bitarray_to_bool_matrix(bit_array) -> np.ndarray:
    if hasattr(bit_array, "to_bool_array"):
        return bit_array.to_bool_array(order="little")
    strings = bit_array.get_bitstrings()
    return np.array([[ch == "1" for ch in reversed(s)] for s in strings], dtype=bool)


def zval(bits: np.ndarray) -> np.ndarray:
    return 1.0 - 2.0 * bits.astype(np.float64)


def run_local_chsh_math_check() -> None:
    print("=== LOCAL Y-Z PLANE CHSH + XY8 SANITY CHECK (0 QPU SECONDS) ===")
    sampler = StatevectorSampler()
    settings = ["A0B0", "A0B1", "A1B0", "A1B1", "XX"]
    for label, theta in [
        ("Max Passive +ZZ (theta=+pi/2)", +np.pi / 2),
        ("Max Passive -ZZ (theta=-pi/2)", -np.pi / 2),
        ("Zero ZZ (theta=0)", 0.0),
    ]:
        circs = []
        for s in settings:
            qc = QuantumCircuit(2)
            qc.h([0, 1])
            # Split RZZ across all 8 XY8 segments to verify XY8 commutes identically with ZZ
            for axis in XY8_SEQ:
                if theta != 0:
                    qc.rzz(theta / 8.0, 0, 1)
                apply_xy8_pulse(qc, 0, axis)
                apply_xy8_pulse(qc, 1, axis)
            apply_chsh_basis(qc, 0, 1, s)
            qc.measure_all()
            circs.append(qc)
        res = sampler.run(circs, shots=8192).result()
        E = {}
        for i, s in enumerate(settings):
            z = zval(bitarray_to_bool_matrix(res[i].data.meas))
            E[s] = float(np.mean(z[:, 0] * z[:, 1]))
        S = E["A0B0"] + E["A0B1"] + E["A1B0"] - E["A1B1"]
        t_yz = (E["A0B0"] + E["A0B1"]) / np.sqrt(2.0)
        t_zy = (E["A1B0"] - E["A1B1"]) / np.sqrt(2.0)
        w_sym = E["XX"] + abs(S) / np.sqrt(2.0)
        f_bell = 0.25 * (1.0 + w_sym)
        print(
            f"  {label:30s} | S={S:+.4f} (|S|={abs(S):.4f}) | "
            f"Tyz={t_yz:+.3f} Tzy={t_zy:+.3f} <XX>={E['XX']:+.4f} | F_Bell={f_bell:.4f}"
        )
        if abs(theta) > 1.0:
            assert abs(S) > 2.75 and f_bell > 0.98, f"Expected near-ideal Bell violation, got |S|={abs(S)}, F={f_bell}"
        else:
            assert abs(S) < 0.08, f"Expected null CHSH for theta=0, got |S|={abs(S)}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--validate", action="store_true", help="Run local math + transpilation audit only (0s QPU)")
    args = parser.parse_args()

    if args.validate:
        run_local_chsh_math_check()

    service = get_service()
    backend = service.backend("ibm_marrakesh")
    n_q = backend.num_qubits
    dt = getattr(backend.target, "dt", None) or getattr(backend, "dt", 4e-9)
    p_align = getattr(backend.target, "pulse_alignment", 1) or 1
    a_align = getattr(backend.target, "acquire_alignment", 1) or 1
    align = int(np.lcm(np.lcm(p_align, a_align), 16))

    # Verify all pairs are physically connected and strictly non-adjacent to each other
    edges = {tuple(sorted(e)) for e in backend.coupling_map.get_edges()}
    used: set[int] = set()
    for name, a, b in TARGET_PAIRS:
        assert tuple(sorted((a, b))) in edges, f"{name} ({a},{b}) is not a physical coupler!"
        assert a not in used and b not in used, f"Shared qubit collision in {name}!"
        for u in used:
            assert tuple(sorted((a, u))) not in edges and tuple(sorted((b, u))) not in edges, (
                f"Buffer violation between {name} and Q{u}!"
            )
        used.update((a, b))

    settings = ["A0B0", "A0B1", "A1B0", "A1B1", "XX"]
    named_circs = []
    actual_delays = {}
    for d_us in DELAYS_US:
        ht = aligned_half_tau_ticks(d_us, dt, align)
        actual_us = 16.0 * ht * dt * 1e6
        actual_delays[str(int(d_us))] = actual_us
        for s in settings:
            cname = f"xy8_t{int(d_us)}_{s}"
            named_circs.append((cname, build_xy8_chsh_circuit(n_q, TARGET_PAIRS, ht, s, cname)))

    names = [nc[0] for nc in named_circs]
    circs = [nc[1] for nc in named_circs]

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=0,
        initial_layout=list(range(n_q)),
        routing_method="none",
    )
    isa_circs = pm.run(circs)

    transpilation_audit = []
    print(f"\n=== TRANSPILATION AUDIT ({len(isa_circs)} CIRCUITS, {SHOTS} SHOTS EACH, 0 CZ GATES) ===")
    for name, qc in zip(names, isa_circs):
        ops = dict(qc.count_ops())
        assert ops.get("cz", 0) == 0, f"Unexpected CZ in {name}!"
        assert ops.get("swap", 0) == 0, f"Unexpected SWAP in {name}!"
        assert ops.get("delay", 0) == 9 * 2 * len(TARGET_PAIRS), f"Unexpected delay count in {name}!"
        assert ops.get("x", 0) == 8 * 2 * len(TARGET_PAIRS), f"Expected exact 8 XY8 X pulses/qubit, got {ops.get('x', 0)} in {name}!"
        transpilation_audit.append({
            "name": name,
            "depth": int(qc.depth()),
            "cz": int(ops.get("cz", 0)),
            "delay": int(ops.get("delay", 0)),
            "x": int(ops.get("x", 0)),
            "sx": int(ops.get("sx", 0)),
            "rz": int(ops.get("rz", 0)),
        })
        print(f"  {name:16s} | depth={qc.depth():2d} | cz={ops.get('cz',0)} | delay={ops.get('delay',0):2d} | x={ops.get('x',0):2d} | sx={ops.get('sx',0):2d}")
    print(f"  Verified all {len(isa_circs)} circuits: 0 CZs, 0 SWAPs, 8 XY8 pulses/qubit, actual delays={actual_delays} us.")

    if args.validate:
        print("\nValidation passed! Remove --validate to launch the Zero-Gate CHSH Moonshot live on ibm_marrakesh.")
        return

    sampler = Sampler(mode=backend)
    job = sampler.run(isa_circs, shots=SHOTS)
    print(f"\nSubmitted Job ID: {job.job_id()} ({len(isa_circs)} circuits x {SHOTS} shots)...")
    result = job.result()

    # Collect usage metrics cleanly (never storing CRNs or secrets)
    usage_info = {}
    try:
        jm = job.metrics()
        usage_info["qpu_charge_time_seconds"] = jm.get("usage", {}).get("quantum_seconds")
        usage_info["billed_seconds"] = jm.get("usage", {}).get("seconds")
    except Exception:
        pass
    try:
        acct_u = service.usage()
        usage_info["quota_consumed_seconds"] = acct_u.get("usage_consumed_seconds")
        usage_info["quota_limit_seconds"] = acct_u.get("usage_limit_seconds")
        usage_info["quota_remaining_seconds"] = acct_u.get("usage_remaining_seconds")
    except Exception:
        pass

    mats = {names[i]: bitarray_to_bool_matrix(result[i].data.meas) for i in range(len(names))}
    np.savez_compressed(OUTPUT_NPZ, **mats)
    with open(OUTPUT_META, "w", encoding="utf-8") as f:
        json.dump({
            "experiment": "Experiment #4B: Zero-Gate XY8 CHSH Moonshot on ibm_marrakesh",
            "backend": backend.name,
            "job_id": job.job_id(),
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "shots": SHOTS,
            "dt_sec": dt,
            "alignment_dt": align,
            "xy8_sequence": XY8_SEQ,
            "actual_delays_us": actual_delays,
            "target_pairs": [{"name": n, "a": a, "b": b} for n, a, b in TARGET_PAIRS],
            "circuit_names": names,
            "transpilation": transpilation_audit,
            "usage": usage_info,
            "versions": {
                "qiskit": qiskit.__version__,
                "qiskit_ibm_runtime": qiskit_ibm_runtime.__version__,
            },
        }, f, indent=2)
    print(f"Saved raw dataset -> {OUTPUT_NPZ.name} & {OUTPUT_META.name}")
    if usage_info:
        print(f"Usage: {usage_info}\n")

    print("=== ZERO-GATE XY8 CHSH & BELL FIDELITY RESULTS (0 CZ GATES!) ===")
    print("  CHSH Classical Limit: |S| <= 2.000  |  Separability Limit: F_Bell <= 0.500\n")
    for d_us in DELAYS_US:
        print(f"--- XY8 Idle Delay t = {actual_delays[str(int(d_us))]:.2f} us ---")
        for name, a, b in TARGET_PAIRS:
            E, SE = {}, {}
            for s in settings:
                z = zval(mats[f"xy8_t{int(d_us)}_{s}"])
                prod = z[:, a] * z[:, b]
                E[s] = float(prod.mean())
                SE[s] = float(prod.std(ddof=1) / np.sqrt(SHOTS))

            S_val = E["A0B0"] + E["A0B1"] + E["A1B0"] - E["A1B1"]
            se_S = float(np.sqrt(SE["A0B0"]**2 + SE["A0B1"]**2 + SE["A1B0"]**2 + SE["A1B1"]**2))
            t_yz = (E["A0B0"] + E["A0B1"]) / np.sqrt(2.0)
            t_zy = (E["A1B0"] - E["A1B1"]) / np.sqrt(2.0)

            w_sym = E["XX"] + abs(S_val) / np.sqrt(2.0)
            se_w = float(np.sqrt(SE["XX"]**2 + (se_S / np.sqrt(2.0))**2))
            f_bell = 0.25 * (1.0 + w_sym)
            se_f = 0.25 * se_w
            sig_ent = (w_sym - 1.0) / se_w
            sig_chsh = (abs(S_val) - 2.0) / se_S

            tag = " *** ZERO-GATE BELL VIOLATION!! ***" if sig_chsh > 2.5 else (
                  " [ZERO-GATE ENTANGLED]" if sig_ent > 3.0 else "")
            print(
                f"  {name:16s} | S={S_val:+.4f} (|S|={abs(S_val):.4f}+/-{se_S:.4f}, {sig_chsh:+.1f}s vs 2.0) | "
                f"Tyz={t_yz:+.3f} Tzy={t_zy:+.3f} XX={E['XX']:+.3f} | "
                f"W_sym={w_sym:.3f}+/-{se_w:.3f} F_Bell={f_bell:.3f}+/-{se_f:.3f} ({sig_ent:+.1f}s){tag}"
            )
        print()


if __name__ == "__main__":
    main()
