"""Offline forensics analysis, publication figures, and circuit snapshots for
Experiment #4: The Dark-Physics Autopsy on ibm_marrakesh (0s QPU time).

Reads:
    marrakesh_dark_physics_raw.npz   (or data/marrakesh_dark_physics_raw.npz)
    marrakesh_dark_physics_meta.json (or data/marrakesh_dark_physics_meta.json)

Generates:
    - marrakesh_dark_physics_overview.png         (4-panel master autopsy dashboard)
    - marrakesh_dark_physics_wafer_and_decay.png  (156q parasitic-ZZ wafer map + Q029/Q102 breakdown)
    - marrakesh_dark_physics_summary.json         (full machine-readable metrics)
    - circuits/dark_physics_autopsy_circuits.png  (3-phase representative circuit schematic)
    - circuits/dark_physics_autopsy_circuits.txt  (ASCII schematics)
    - circuits/dark_physics_phase2_witness_3q.qasm (OpenQASM 3 export of Phase 2 witness)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from qiskit import QuantumCircuit
from qiskit.qasm3 import dumps as qasm3_dumps
from scipy.stats import pearsonr

ROOT = Path(__file__).resolve().parent

# Verified Experiment #1 (Job dc7d6dls2omc738jf94g) zero_0us & one_0us baselines for Phase 3 qubits,
# used as fallback when running standalone inside the Experiment #4 repository.
EXP1_BASELINE_FALLBACK = {
    7:   {"zero_0us": 0.0220, "one_0us": 0.9829},
    8:   {"zero_0us": 0.0005, "one_0us": 0.9946},
    87:  {"zero_0us": 0.0020, "one_0us": 0.9902},
    97:  {"zero_0us": 0.0039, "one_0us": 0.9912},
    110: {"zero_0us": 0.0156, "one_0us": 0.9941},
    111: {"zero_0us": 0.0259, "one_0us": 0.9707},
    131: {"zero_0us": 0.0083, "one_0us": 0.9780},
    138: {"zero_0us": 0.0757, "one_0us": 0.9453},
    28:  {"zero_0us": 0.0063, "one_0us": 0.9692},
    29:  {"zero_0us": 0.0029, "one_0us": 0.9800},
    101: {"zero_0us": 0.0210, "one_0us": 0.9463},
    102: {"zero_0us": 0.0010, "one_0us": 0.9219},
    0:   {"zero_0us": 0.0015, "one_0us": 0.9951},
    1:   {"zero_0us": 0.0244, "one_0us": 0.9805},
    12:  {"zero_0us": 0.0107, "one_0us": 0.9819},
    11:  {"zero_0us": 0.0029, "one_0us": 0.9468},
}


def resolve_paths() -> tuple[Path, Path, Path, Path]:
    """Support both workspace-root layout and standalone repo (data/ + results/) layout."""
    if (ROOT / "data" / "marrakesh_dark_physics_raw.npz").exists():
        npz_path = ROOT / "data" / "marrakesh_dark_physics_raw.npz"
        meta_path = ROOT / "data" / "marrakesh_dark_physics_meta.json"
        out_dir = ROOT / "results"
    else:
        npz_path = ROOT / "marrakesh_dark_physics_raw.npz"
        meta_path = ROOT / "marrakesh_dark_physics_meta.json"
        out_dir = ROOT
    circuit_dir = out_dir / "circuits"
    out_dir.mkdir(parents=True, exist_ok=True)
    circuit_dir.mkdir(parents=True, exist_ok=True)
    return npz_path, meta_path, out_dir, circuit_dir


def load_exp1_baselines(phase3_qubits: list[int]) -> dict[int, dict[str, float]]:
    exp1_npz = ROOT / "marrakesh_seismograph_raw.npz"
    if exp1_npz.exists():
        e1 = np.load(exp1_npz)
        return {
            q: {
                "zero_0us": float(e1["zero_0us"][:, q].mean()),
                "one_0us": float(e1["one_0us"][:, q].mean()),
            }
            for q in phase3_qubits
        }
    return {q: EXP1_BASELINE_FALLBACK[q] for q in phase3_qubits if q in EXP1_BASELINE_FALLBACK}


def z_vals(mat: np.ndarray, q: int) -> np.ndarray:
    return 1.0 - 2.0 * mat[:, q].astype(np.float64)


def mean_se(arr: np.ndarray) -> tuple[float, float]:
    return float(arr.mean()), float(arr.std(ddof=1) / np.sqrt(len(arr)))


def r_and_z(mat: np.ndarray, qa: int, qb: int) -> tuple[float, float]:
    a = mat[:, qa].astype(np.float64)
    b = mat[:, qb].astype(np.float64)
    if a.std() == 0 or b.std() == 0:
        return 0.0, 0.0
    r, _ = pearsonr(a, b)
    return float(r), float(r * np.sqrt(len(a)))


def compute_all_metrics(data: np.lib.npyio.NpzFile, meta: dict) -> dict:
    n_shots = int(meta["shots"])
    phase3_qubits = [q for b in meta["phase3_bonds"] for q in (b["a"], b["b"])]
    exp1_ref = load_exp1_baselines(phase3_qubits)

    # --- Phase 1 ---
    p1_rows = []
    for t in meta["triads_p1"]:
        a, b, c = t["nodes"]
        r_b0, z_b0 = r_and_z(data["p1_iso_B0"], a, c)
        r_b1, z_b1 = r_and_z(data["p1_iso_B1"], a, c)
        r_bpz, z_bpz = r_and_z(data["p1_iso_Bplus_Z"], a, c)
        r_bpx, z_bpx = r_and_z(data["p1_iso_Bplus_X"], a, c)
        r_echo, z_echo = r_and_z(data["p1_iso_Becho_X"], a, c)
        r_full, z_full = r_and_z(data["p1_fullchip_ram30"], a, c)
        dp_a = float(data["p1_iso_B1"][:, a].mean() - data["p1_iso_B0"][:, a].mean())
        dp_c = float(data["p1_iso_B1"][:, c].mean() - data["p1_iso_B0"][:, c].mean())
        r_ab, _ = r_and_z(data["p1_iso_Bplus_Z"], a, b)
        r_bc, _ = r_and_z(data["p1_iso_Bplus_Z"], b, c)
        p1_rows.append({
            "name": t["name"],
            "role": t["role"],
            "nodes": [a, b, c],
            "r_B0": r_b0, "z_B0": z_b0,
            "r_B1": r_b1, "z_B1": z_b1,
            "r_Bplus_Z": r_bpz, "z_Bplus_Z": z_bpz,
            "r_Bplus_X": r_bpx, "z_Bplus_X": z_bpx,
            "r_Becho_X": r_echo, "z_Becho_X": z_echo,
            "r_full156": r_full, "z_full156": z_full,
            "dP1_A": dp_a, "dP1_C": dp_c,
            "r_AB_Bplus_Z": r_ab, "r_BC_Bplus_Z": r_bc,
        })

    # --- Phase 2 ---
    p2_by_delay: dict[str, list[dict]] = {}
    bond_xi_map: dict[tuple[int, int], float] = {}
    for t_us in [40, 80]:
        m_xxx = data[f"p2_t{t_us}_XXX"]
        m_yzy = data[f"p2_t{t_us}_YZY"]
        m_zyz = data[f"p2_t{t_us}_ZYZ"]
        rows = []
        for t in meta["triads_p2"]:
            a, b, c = t["nodes"]
            xxx, se_xxx = mean_se(z_vals(m_xxx, a) * z_vals(m_xxx, b) * z_vals(m_xxx, c))
            xx_ab, se_xx_ab = mean_se(z_vals(m_xxx, a) * z_vals(m_xxx, b))
            xx_bc, se_xx_bc = mean_se(z_vals(m_xxx, b) * z_vals(m_xxx, c))

            ya, zb, yc = z_vals(m_yzy, a), z_vals(m_yzy, b), z_vals(m_yzy, c)
            yz_ab, se_yz_ab = mean_se(ya * zb)
            zy_bc, se_zy_bc = mean_se(zb * yc)
            c_yz_ab = float(yz_ab - ya.mean() * zb.mean())
            c_zy_bc = float(zy_bc - zb.mean() * yc.mean())

            za, yb, zc = z_vals(m_zyz, a), z_vals(m_zyz, b), z_vals(m_zyz, c)
            zy_ab, se_zy_ab = mean_se(za * yb)
            yz_bc, se_yz_bc = mean_se(yb * zc)
            c_zy_ab = float(zy_ab - za.mean() * yb.mean())
            c_yz_bc = float(yz_bc - yb.mean() * zc.mean())

            w3_a = abs(xxx) + abs(yz_ab)
            se_w3_a = float(np.hypot(se_xxx, se_yz_ab))
            w3_c = abs(xxx) + abs(zy_bc)
            se_w3_c = float(np.hypot(se_xxx, se_zy_bc))

            w2_ab_yz = abs(xx_ab) + abs(yz_ab)
            se_w2_ab_yz = float(np.hypot(se_xx_ab, se_yz_ab))
            w2_ab_zy = abs(xx_ab) + abs(zy_ab)
            se_w2_ab_zy = float(np.hypot(se_xx_ab, se_zy_ab))

            w2_bc_zy = abs(xx_bc) + abs(zy_bc)
            se_w2_bc_zy = float(np.hypot(se_xx_bc, se_zy_bc))
            w2_bc_yz = abs(xx_bc) + abs(yz_bc)
            se_w2_bc_yz = float(np.hypot(se_xx_bc, se_yz_bc))

            # Complete 3-stabilizer Bell-state fidelity witness:
            # W_sym = <XX> + s * (<YZ> + <ZY>) <= 1.000  <=>  F_Bell = (1 + W_sym)/4 <= 0.500
            s_ab = 1.0 if (yz_ab + zy_ab) >= 0 else -1.0
            w_sym_ab = xx_ab + s_ab * (yz_ab + zy_ab)
            se_w_sym_ab = float(np.sqrt(se_xx_ab**2 + se_yz_ab**2 + se_zy_ab**2))
            f_bell_ab = 0.25 * (1.0 + w_sym_ab)
            se_f_bell_ab = 0.25 * se_w_sym_ab
            sigma_ent_ab = (w_sym_ab - 1.0) / se_w_sym_ab

            s_bc = 1.0 if (yz_bc + zy_bc) >= 0 else -1.0
            w_sym_bc = xx_bc + s_bc * (yz_bc + zy_bc)
            se_w_sym_bc = float(np.sqrt(se_xx_bc**2 + se_yz_bc**2 + se_zy_bc**2))
            f_bell_bc = 0.25 * (1.0 + w_sym_bc)
            se_f_bell_bc = 0.25 * se_w_sym_bc
            sigma_ent_bc = (w_sym_bc - 1.0) / se_w_sym_bc

            xi_ab_khz = None
            xi_bc_khz = None
            if t_us == 40:
                if xx_ab > 0.15 and c_yz_ab * c_zy_ab > 0:
                    sin_ab = np.sqrt(abs(c_yz_ab * c_zy_ab) / xx_ab)
                    xi_ab_khz = float(np.arcsin(np.clip(sin_ab, 0.0, 1.0)) / (np.pi * 40e-6) / 1e3)
                elif abs(c_yz_ab) < 0.03:
                    xi_ab_khz = 0.0
                if xx_bc > 0.15 and c_zy_bc * c_yz_bc > 0:
                    sin_bc = np.sqrt(abs(c_zy_bc * c_yz_bc) / xx_bc)
                    xi_bc_khz = float(np.arcsin(np.clip(sin_bc, 0.0, 1.0)) / (np.pi * 40e-6) / 1e3)
                elif abs(c_zy_bc) < 0.03:
                    xi_bc_khz = 0.0

                if xi_ab_khz is not None:
                    bond_xi_map[(min(a, b), max(a, b))] = xi_ab_khz
                if xi_bc_khz is not None:
                    bond_xi_map[(min(b, c), max(b, c))] = xi_bc_khz

            rows.append({
                "name": t["name"],
                "role": t["role"],
                "nodes": [a, b, c],
                "xxx": xxx, "se_xxx": se_xxx,
                "xx_ab": xx_ab, "se_xx_ab": se_xx_ab,
                "xx_bc": xx_bc, "se_xx_bc": se_xx_bc,
                "yz_ab": yz_ab, "se_yz_ab": se_yz_ab,
                "c_yz_ab": c_yz_ab, "z_c_yz_ab": c_yz_ab / se_yz_ab,
                "zy_bc": zy_bc, "se_zy_bc": se_zy_bc,
                "c_zy_bc": c_zy_bc, "z_c_zy_bc": c_zy_bc / se_zy_bc,
                "zy_ab": zy_ab, "c_zy_ab": c_zy_ab,
                "yz_bc": yz_bc, "c_yz_bc": c_yz_bc,
                "w3_A_BC": w3_a, "se_w3_A_BC": se_w3_a,
                "w3_AB_C": w3_c, "se_w3_AB_C": se_w3_c,
                "w2_AB_YZ": w2_ab_yz, "se_w2_AB_YZ": se_w2_ab_yz,
                "w2_AB_ZY": w2_ab_zy, "se_w2_AB_ZY": se_w2_ab_zy,
                "w2_BC_ZY": w2_bc_zy, "se_w2_BC_ZY": se_w2_bc_zy,
                "w2_BC_YZ": w2_bc_yz, "se_w2_BC_YZ": se_w2_bc_yz,
                "w_sym_AB": w_sym_ab, "se_w_sym_AB": se_w_sym_ab,
                "f_bell_AB": f_bell_ab, "se_f_bell_AB": se_f_bell_ab, "sigma_ent_AB": sigma_ent_ab,
                "w_sym_BC": w_sym_bc, "se_w_sym_BC": se_w_sym_bc,
                "f_bell_BC": f_bell_bc, "se_f_bell_BC": se_f_bell_bc, "sigma_ent_BC": sigma_ent_bc,
                "xi_AB_kHz": xi_ab_khz,
                "xi_BC_kHz": xi_bc_khz,
            })
        p2_by_delay[f"{t_us}us"] = rows

    # --- Phase 2 NNN (80 us) ---
    nnn_rows = []
    m_nnn_xx = data["p2_t80_NNN_XX"]
    m_nnn_yz = data["p2_t80_NNN_YZ"]
    for t in meta["triads_p2"]:
        a, b, c = t["nodes"]
        xx, se_xx = mean_se(z_vals(m_nnn_xx, a) * z_vals(m_nnn_xx, c))
        ya, zc = z_vals(m_nnn_yz, a), z_vals(m_nnn_yz, c)
        yz, se_yz = mean_se(ya * zc)
        c_yz = float(yz - ya.mean() * zc.mean())
        nnn_rows.append({
            "name": t["name"],
            "nodes": [a, b, c],
            "xx_AC": xx, "se_xx_AC": se_xx,
            "yz_AC": yz, "se_yz_AC": se_yz,
            "c_yz_AC": c_yz, "z_c_yz_AC": c_yz / se_yz,
            "w_NNN": abs(xx) + abs(yz),
        })

    # --- Phase 3 ---
    p3_rows = []
    mid_qubits = {t["nodes"][1] for t in meta["triads_p2"]}
    for bond in meta["phase3_bonds"]:
        name, qa, qb = bond["name"], bond["a"], bond["b"]
        for q in (qa, qb):
            p_norm, p_flip, s_val, var_s = {}, {}, {}, {}
            for k in [0, 12, 24]:
                bn = data[f"p3_cz{k}_norm"][:, q].astype(np.float64)
                bf = data[f"p3_cz{k}_flip"][:, q].astype(np.float64)
                p_norm[k] = float(bn.mean())
                p_flip[k] = float(bf.mean())
                s_val[k] = p_norm[k] + p_flip[k]
                var_s[k] = float(bn.var(ddof=1) / n_shots + bf.var(ddof=1) / n_shots)
            ds12 = s_val[12] - s_val[0]
            ds24 = s_val[24] - s_val[0]
            se24 = float(np.sqrt(var_s[24] + var_s[0]))
            z24 = ds24 / se24 if se24 > 0 else 0.0
            is_mid = q in mid_qubits
            p3_rows.append({
                "bond": name,
                "qubit": q,
                "is_middle_B": is_mid,
                "exp1_zero_0us": exp1_ref[q]["zero_0us"],
                "exp1_one_0us": exp1_ref[q]["one_0us"],
                "idle_30us_B0": float(data["p1_iso_B0"][:, q].mean()) if is_mid else None,
                "idle_80us_NNN_XX": float(data["p2_t80_NNN_XX"][:, q].mean()) if is_mid else None,
                "idle_80us_NNN_YZ": float(data["p2_t80_NNN_YZ"][:, q].mean()) if is_mid else None,
                "P1_norm_0": p_norm[0], "P1_flip_0": p_flip[0], "S_0": s_val[0],
                "P1_norm_12": p_norm[12], "P1_flip_12": p_flip[12], "S_12": s_val[12],
                "P1_norm_24": p_norm[24], "P1_flip_24": p_flip[24], "S_24": s_val[24],
                "dS12": ds12, "dS24": ds24, "se24": se24, "z24": z24,
            })

    return {
        "job_id": meta["job_id"],
        "backend": meta["backend"],
        "timestamp_utc": meta["timestamp_utc"],
        "shots": n_shots,
        "usage": meta["usage"],
        "phase1": p1_rows,
        "phase2": p2_by_delay,
        "phase2_nnn_80us": nnn_rows,
        "phase3": p3_rows,
        "bond_xi_kHz": {f"Q{u:03d}-Q{v:03d}": val for (u, v), val in sorted(bond_xi_map.items())},
    }


def style_ax(ax, bg="#111827"):
    ax.set_facecolor(bg)
    ax.tick_params(colors="#d1d5db", labelsize=9.5)
    for spine in ax.spines.values():
        spine.set_color("#374151")
        spine.set_linewidth(0.9)
    ax.grid(True, color="#1f2937", linestyle="--", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)


def plot_overview_dashboard(summary: dict, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(19.5, 13.0), facecolor="#0b1120")
    gs = fig.add_gridspec(2, 2, hspace=0.33, wspace=0.22, left=0.078, right=0.975, top=0.90, bottom=0.07)

    fig.suptitle(
        "Experiment #4: The Dark-Physics Autopsy on ibm_marrakesh (Job dc7fl62nj2vs73dodmj0 · 20 Circuits × 2,048 Shots · 15s QPU)",
        fontsize=15.5, fontweight="bold", color="#f8fafc", y=0.965,
    )
    fig.text(
        0.5, 0.934,
        "Phase 1: Middle-qubit ZZ relay proved (0 direct NNN)  |  Phase 2: ZERO-GATE ENTANGLEMENT CERTIFIED on Q001–Q002 (W_sym = 1.341, F_Bell = 0.585, +10.0σ!)  |  Phase 3: Q029/Q102 broke at 0 CZs",
        ha="center", fontsize=10.2, color="#93c5fd",
    )

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Phase 1 — Static ZZ Shifts + Relay Switch Inset
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)
    p1 = summary["phase1"]
    short_names = [
        f"{r['name'].replace('ghost_', '').replace('cz_defect_', 'CZ:').replace('clean_', '')}\n"
        f"({r['nodes'][0]:03d}-{r['nodes'][1]:03d}-{r['nodes'][2]:03d})"
        for r in p1
    ]
    x = np.arange(len(p1))
    w = 0.36
    abs_dpa = [abs(r["dP1_A"]) for r in p1]
    abs_dpc = [abs(r["dP1_C"]) for r in p1]
    axA.bar(x - w / 2, abs_dpa, width=w, color="#38bdf8", edgecolor="#0f172a", label="|ΔP₁(A)| when B flips |0⟩→|1⟩")
    axA.bar(x + w / 2, abs_dpc, width=w, color="#f59e0b", edgecolor="#0f172a", label="|ΔP₁(C)| when B flips |0⟩→|1⟩")
    axA.set_xticks(x)
    axA.set_xticklabels(short_names, fontsize=7.8, rotation=18, ha="right")
    axA.set_ylabel("Ramsey Shift |ΔP₁| at 30 µs (0 CZs)", fontsize=10)
    axA.set_ylim(0, 0.56)
    axA.set_title("A. Phase 1: Static ZZ Relay Shift on Outer Qubits A & C When Middle Qubit B Flips", fontsize=11.5, color="#f8fafc", pad=10)
    axA.legend(loc="upper left", fontsize=8.3, facecolor="#0f172a", edgecolor="#334155")

    # Inset showing Q007-Q008-Q009 surgical relay switch across all 5 B settings
    inset = axA.inset_axes([0.44, 0.51, 0.53, 0.41])
    style_ax(inset, bg="#0b1325")
    g007 = [r for r in p1 if r["name"] == "ghost_Q007_009"][0]
    conds = ["B=|0⟩", "B=|1⟩", "B=+|Z", "B=+|X", "B echo"]
    vals = [g007["r_B0"], g007["r_B1"], g007["r_Bplus_Z"], g007["r_Bplus_X"], g007["r_Becho_X"]]
    cols = ["#64748b", "#64748b", "#10b981", "#34d399", "#f43f5e"]
    se_r = 1.0 / np.sqrt(summary["shots"])
    inset.axhline(0, color="#94a3b8", linewidth=0.8)
    inset.bar(range(len(conds)), vals, color=cols, width=0.60, yerr=se_r,
              error_kw=dict(ecolor="#e2e8f0", elinewidth=1.0, capsize=2.5))
    inset.set_xticks(range(len(conds)))
    inset.set_xticklabels(conds, fontsize=7.5)
    inset.set_ylabel("r(Q007, Q009)", fontsize=7.8)
    inset.set_ylim(-0.088, 0.128)
    inset.set_title("Q007–Q008–Q009 Relay Switch (r = +0.079, +3.6σ)", fontsize=8.2, color="#a7f3d0", pad=4)
    inset.annotate("ON (+3.6σ)", xy=(2, 0.079), xytext=(2.0, 0.106), ha="center", fontsize=7.3, fontweight="bold", color="#34d399")
    inset.annotate("Flip (-2.2σ)", xy=(4, -0.049), xytext=(3.85, -0.081), ha="center", fontsize=7.1, color="#fda4af")

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Phase 2 — Connected ZZ Correlators vs. Null NNN
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)
    p2_40 = summary["phase2"]["40us"]
    p2_80 = summary["phase2"]["80us"]
    nnn = summary["phase2_nnn_80us"]
    labels_b = [
        f"{r['name'].replace('ghost_', '').replace('cz_defect_', 'CZ:').replace('clean_', '')}\n"
        f"({r['nodes'][0]:03d}-{r['nodes'][1]:03d}-{r['nodes'][2]:03d})"
        for r in p2_40
    ]
    xb = np.arange(len(p2_40))
    bw = 0.25
    ab80 = [r["c_yz_ab"] for r in p2_80]
    ab80_se = [r["se_yz_ab"] for r in p2_80]
    bc80 = [r["c_zy_bc"] for r in p2_80]
    bc80_se = [r["se_zy_bc"] for r in p2_80]
    nnn_v = [r["c_yz_AC"] for r in nnn]
    nnn_se = [r["se_yz_AC"] for r in nnn]

    axB.axhline(0, color="#94a3b8", linewidth=0.9)
    axB.bar(xb - bw, ab80, width=bw, color="#38bdf8", edgecolor="#0f172a",
            yerr=ab80_se, error_kw=dict(ecolor="#e2e8f0", elinewidth=1.0, capsize=2),
            label="Bond A–B: conn⟨Y_A Z_B⟩ @ 80 µs (hop = 1)")
    axB.bar(xb, bc80, width=bw, color="#a855f7", edgecolor="#0f172a",
            yerr=bc80_se, error_kw=dict(ecolor="#e2e8f0", elinewidth=1.0, capsize=2),
            label="Bond B–C: conn⟨Z_B Y_C⟩ @ 80 µs (hop = 1)")
    axB.bar(xb + bw, nnn_v, width=bw, color="#f43f5e", edgecolor="#0f172a",
            yerr=nnn_se, error_kw=dict(ecolor="#e2e8f0", elinewidth=1.0, capsize=2),
            label="Direct NNN A··C: conn⟨Y_A Z_C⟩ @ 80 µs (hop = 2, B=|0⟩)")

    # Annotate peak sigma values cleanly
    for idx, (r80, r40) in enumerate(zip(p2_80, p2_40)):
        top_v = max(r80["c_yz_ab"], r80["c_zy_bc"])
        if r80["name"] == "clean_ctrl_1":
            axB.text(idx, top_v + 0.032, "+28.7σ\n(3.75 kHz)", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#e9d5ff")
        elif r80["name"] == "ghost_Q110_112":
            axB.text(idx, top_v + 0.032, "+20.0σ\n(4.06 kHz)", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#e9d5ff")
        elif r80["name"] == "ghost_Q087_107":
            axB.text(idx, top_v + 0.032, "+18.7σ", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#e9d5ff")
        elif r80["name"] == "ghost_Q007_009":
            axB.text(idx, top_v + 0.032, "+17.0σ", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#e9d5ff")
        elif r80["name"] == "ghost_Q131_151":
            axB.text(idx - bw, r80["c_yz_ab"] + 0.032, "+15.2σ", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#bae6fd")

    axB.set_xticks(xb)
    axB.set_xticklabels(labels_b, fontsize=8.0, rotation=16, ha="right")
    axB.set_ylabel("Connected Hahn-Echo Correlator (0 CZs)", fontsize=10)
    axB.set_ylim(-0.07, 0.68)
    axB.set_title("B. Phase 2: Coherent Zero-Gate Quantum ZZ (hop = 1) vs. Exact Zero Direct NNN (hop = 2)", fontsize=11.5, color="#f8fafc", pad=10)
    axB.legend(loc="upper left", fontsize=8.2, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Phase 2 — Certified Zero-Gate Bell Fidelity W_sym
    # ------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)
    # Build ranked 3-term Bell-fidelity witness leaderboard: W_sym = <XX> + s*(<YZ> + <ZY>) <= 1.000
    p2_40_map = {r["name"]: r for r in p2_40}
    p2_80_map = {r["name"]: r for r in p2_80}

    def mk_entry(label: str, xx: float, yz: float, zy: float, w_sym: float, se_w: float, f_b: float, sig: float) -> dict:
        s = 1.0 if (yz + zy) >= 0 else -1.0
        return {
            "label": label,
            "xx": max(0.0, xx),
            "syz": max(0.0, s * yz),
            "szy": max(0.0, s * zy),
            "w_sym": w_sym, "se": se_w, "f_bell": f_b, "sigma": sig,
        }

    r_c1_40 = p2_40_map["clean_ctrl_1"]
    r_c1_80 = p2_80_map["clean_ctrl_1"]
    r_110 = p2_40_map["ghost_Q110_112"]
    r_131 = p2_40_map["ghost_Q131_151"]
    r_087 = p2_40_map["ghost_Q087_107"]
    r_007 = p2_40_map["ghost_Q007_009"]
    r_c2 = p2_40_map["clean_ctrl_2"]
    r_102 = p2_40_map["cz_defect_Q102"]

    witness_entries = [
        mk_entry("Q001–Q002 (40 µs)\nCtrl 1 [B–C]", r_c1_40["xx_bc"], r_c1_40["yz_bc"], r_c1_40["zy_bc"], r_c1_40["w_sym_BC"], r_c1_40["se_w_sym_BC"], r_c1_40["f_bell_BC"], r_c1_40["sigma_ent_BC"]),
        mk_entry("Q001–Q002 (80 µs)\nCtrl 1 [B–C]", r_c1_80["xx_bc"], r_c1_80["yz_bc"], r_c1_80["zy_bc"], r_c1_80["w_sym_BC"], r_c1_80["se_w_sym_BC"], r_c1_80["f_bell_BC"], r_c1_80["sigma_ent_BC"]),
        mk_entry("Q111–Q112 (40 µs)\nBridge Q110–112", r_110["xx_bc"], r_110["yz_bc"], r_110["zy_bc"], r_110["w_sym_BC"], r_110["se_w_sym_BC"], r_110["f_bell_BC"], r_110["sigma_ent_BC"]),
        mk_entry("Q131–Q138 (40 µs)\nBridge Q131–151", r_131["xx_ab"], r_131["yz_ab"], r_131["zy_ab"], r_131["w_sym_AB"], r_131["se_w_sym_AB"], r_131["f_bell_AB"], r_131["sigma_ent_AB"]),
        mk_entry("Q097–Q107 (40 µs)\nBridge Q087–107", r_087["xx_bc"], r_087["yz_bc"], r_087["zy_bc"], r_087["w_sym_BC"], r_087["se_w_sym_BC"], r_087["f_bell_BC"], r_087["sigma_ent_BC"]),
        mk_entry("Q008–Q009 (40 µs)\nBridge Q007–009", r_007["xx_bc"], r_007["yz_bc"], r_007["zy_bc"], r_007["w_sym_BC"], r_007["se_w_sym_BC"], r_007["f_bell_BC"], r_007["sigma_ent_BC"]),
        mk_entry("Q012–Q011 (40 µs)\nCtrl 2 [A–B]", r_c2["xx_ab"], r_c2["yz_ab"], r_c2["zy_ab"], r_c2["w_sym_AB"], r_c2["se_w_sym_AB"], r_c2["f_bell_AB"], r_c2["sigma_ent_AB"]),
        mk_entry("Q102–Q103 (40 µs)\nCZ-Site Q102", r_102["xx_bc"], r_102["yz_bc"], r_102["zy_bc"], r_102["w_sym_BC"], r_102["se_w_sym_BC"], r_102["f_bell_BC"], r_102["sigma_ent_BC"]),
        mk_entry("Q000–Q001 (40 µs)\nCold Ctrl [A–B]", r_c1_40["xx_ab"], r_c1_40["yz_ab"], r_c1_40["zy_ab"], r_c1_40["w_sym_AB"], r_c1_40["se_w_sym_AB"], r_c1_40["f_bell_AB"], r_c1_40["sigma_ent_AB"]),
    ]

    yc = np.arange(len(witness_entries))
    h = 0.62
    xx_arr = np.array([d["xx"] for d in witness_entries])
    yz_arr = np.array([d["syz"] for d in witness_entries])
    zy_arr = np.array([d["szy"] for d in witness_entries])

    axC.barh(yc, xx_arr, height=h, color="#0ea5e9", edgecolor="#0f172a", label="⟨X_A X_B⟩ stabilizer")
    axC.barh(yc, yz_arr, left=xx_arr, height=h, color="#a855f7", edgecolor="#0f172a", label="s·⟨Y_A Z_B⟩ stabilizer")
    axC.barh(yc, zy_arr, left=xx_arr + yz_arr, height=h, color="#10b981", edgecolor="#0f172a",
             xerr=[d["se"] for d in witness_entries], error_kw=dict(ecolor="#f8fafc", elinewidth=1.2, capsize=2.8),
             label="s·⟨Z_A Y_B⟩ stabilizer  (W_sym = sum; F_Bell = (1+W_sym)/4)")

    axC.axvline(1.0, color="#ef4444", linestyle="--", linewidth=2.2, label="Separability Limit: W_sym = 1.000 (F_Bell = 0.500)")
    axC.axvspan(1.0, 1.88, color="#10b981", alpha=0.09)
    axC.text(1.44, 5.2, "CERTIFIED\nZERO-GATE\nENTANGLED\n(F_Bell > 0.500)", ha="center", va="center",
             fontsize=8.6, fontweight="bold", color="#34d399", alpha=0.85)

    for idx, d in enumerate(witness_entries):
        is_ent = d["sigma"] >= 2.95
        col_txt = "#fde047" if d["sigma"] >= 7.0 else ("#6ee7b7" if is_ent else "#cbd5e1")
        sig_str = f" ({d['sigma']:+.1f}σ)" if (is_ent or idx == len(witness_entries) - 1) else ""
        axC.text(
            d["w_sym"] + d["se"] + 0.02, idx,
            f"W={d['w_sym']:.3f} | F={d['f_bell']:.3f}{sig_str}",
            va="center", fontsize=8.0, fontweight="bold" if is_ent else "normal", color=col_txt,
        )

    axC.set_yticks(yc)
    axC.set_yticklabels([d["label"] for d in witness_entries], fontsize=7.9)
    axC.invert_yaxis()
    axC.set_xlim(0, 1.88)
    axC.set_xlabel("3-Stabilizer Bell Witness W_sym = ⟨XX⟩ + s(⟨YZ⟩ + ⟨ZY⟩)  [0 CZ Gates]", fontsize=9.8)
    axC.set_title("C. Phase 2: Certified Zero-Gate Bell Entanglement (Q001–Q002: W_sym = 1.341, F_Bell = 0.585, +10.0σ!)", fontsize=10.8, color="#f8fafc", pad=10)
    axC.legend(loc="lower right", fontsize=7.6, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Phase 3 — |2> Leakage ΔS24 vs. 0-CZ S@0 Trap
    # ------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)
    p3 = summary["phase3"]
    q_labels = [f"Q{r['qubit']:03d}" for r in p3]
    xd = np.arange(len(p3))

    # Plot S@0 (circles/stems) AND dS24 (bars around 1.0 or split twin? Better: clean deviation from 1.000!)
    # Left y-axis: S@0 - 1.000 (0-CZ Readout/Reset Asymmetry) and S@24 - S@0 (24-CZ |2> Leakage ΔS24)
    s0_dev = [r["S_0"] - 1.0 for r in p3]
    ds24 = [r["dS24"] for r in p3]
    se24 = [r["se24"] for r in p3]

    axD.axhline(0.0, color="#94a3b8", linewidth=1.0)
    axD.axhspan(-0.03, 0.03, color="#10b981", alpha=0.08, label="±3% Null Band (No Isolated CZ |2⟩ Leakage)")

    w3 = 0.38
    colors_s0 = ["#ef4444" if r["qubit"] in (29, 102) else ("#f59e0b" if r["qubit"] == 111 else "#64748b") for r in p3]
    axD.bar(xd - w3 / 2, s0_dev, width=w3, color=colors_s0, edgecolor="#0f172a", label="Baseline Asymmetry at 0 CZs: (S@0 − 1.000)")
    axD.bar(xd + w3 / 2, ds24, width=w3, color="#22d3ee", edgecolor="#0f172a",
            yerr=se24, error_kw=dict(ecolor="#f8fafc", elinewidth=1.0, capsize=2),
            label="24-CZ |2⟩-Leakage Shift: ΔS₂₄ = S@24 − S@0")

    # Callouts for Q029, Q102, Q111
    q_idx = {r["qubit"]: i for i, r in enumerate(p3)}
    axD.annotate("Q029: S@0 = 1.233\n(38% false '1' at 0 CZ!)",
                 xy=(q_idx[29] - w3 / 2, 0.233), xytext=(q_idx[29] - 4.2, 0.195),
                 arrowprops=dict(arrowstyle="->", color="#fca5a5", lw=1.2),
                 fontsize=8.1, fontweight="bold", color="#fecaca",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#450a0a", ec="#ef4444", lw=0.9))
    axD.annotate("Q102: S@0 = 1.073\n(14.8% false '1' at 0 CZ)",
                 xy=(q_idx[102] - w3 / 2, 0.073), xytext=(q_idx[102] - 1.4, 0.125),
                 arrowprops=dict(arrowstyle="->", color="#fca5a5", lw=1.1),
                 fontsize=7.8, fontweight="bold", color="#fecaca",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#450a0a", ec="#ef4444", lw=0.8))
    axD.annotate("Q111: S@0 = 0.944\nΔS₂₄ = −0.022 (−1.8σ)",
                 xy=(q_idx[111] - w3 / 2, -0.056), xytext=(q_idx[111] - 3.6, -0.095),
                 arrowprops=dict(arrowstyle="->", color="#fde68a", lw=1.1),
                 fontsize=7.8, fontweight="bold", color="#fef3c7",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#451a03", ec="#f59e0b", lw=0.8))

    axD.set_xticks(xd)
    axD.set_xticklabels(q_labels, fontsize=8.3, rotation=40, ha="right")
    axD.set_ylabel("Sum-Rule Shift (S = P_norm(1) + P_flip(1))", fontsize=10)
    axD.set_ylim(-0.115, 0.275)
    axD.set_title("D. Phase 3: Isolated 24-CZ |2⟩-Leakage Refuted (All |ΔS₂₄| ≤ 0.024) — Real Breakdown at 0 CZs!", fontsize=11.5, color="#f8fafc", pad=10)
    axD.legend(loc="upper left", fontsize=8.0, facecolor="#0f172a", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def plot_wafer_and_decay(summary: dict, meta: dict, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(19.0, 9.2), facecolor="#0b1120")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.18, left=0.04, right=0.97, top=0.88, bottom=0.09)

    fig.suptitle(
        "ibm_marrakesh Dark-Physics Spatial Map & Spontaneous Q029 / Q102 Degradation Proof (Exp #1 → Exp #4)",
        fontsize=15.0, fontweight="bold", color="#f8fafc", y=0.955,
    )
    fig.text(
        0.5, 0.916,
        "Left: Full 156-qubit Heron r2 lattice with extracted zero-gate parasitic ZZ frequencies ξ (kHz)  |  Right: Un-gated idle |0⟩ excitation proving Q029 & Q102 degraded between Exp #1 and Exp #4",
        ha="center", fontsize=10.2, color="#93c5fd",
    )

    # ------------------------------------------------------------------
    # Panel A (Left): 156-Qubit Heavy-Hex Wafer Map
    # ------------------------------------------------------------------
    axW = fig.add_subplot(gs[0, 0])
    axW.set_facecolor("#0f172a")
    raw_coords = meta["coords"]
    if isinstance(raw_coords, list):
        coords = {i: (float(v[0]), float(v[1])) for i, v in enumerate(raw_coords)}
    else:
        coords = {int(k): (float(v[0]), float(v[1])) for k, v in raw_coords.items()}
    # Check orientation: spread wider horizontally? Let's inspect aspect from coords
    xs = [c[0] for c in coords.values()]
    ys = [c[1] for c in coords.values()]
    # If x-span < y-span, swap so chip lies horizontally (landscape)
    swap_xy = (max(xs) - min(xs)) < (max(ys) - min(ys))
    pos = {q: (coords[q][1], -coords[q][0]) if swap_xy else (coords[q][0], -coords[q][1]) for q in coords}

    # Draw background heavy-hex edges
    bg_segs = [[pos[u], pos[v]] for u, v in meta["edges"]]
    axW.add_collection(LineCollection(bg_segs, colors="#334155", linewidths=1.1, alpha=0.65, zorder=1))

    # Draw background qubits
    all_q = sorted(pos.keys())
    axW.scatter([pos[q][0] for q in all_q], [pos[q][1] for q in all_q],
                s=34, color="#1e293b", edgecolors="#475569", linewidths=0.8, zorder=2)

    # Parse parasitic ZZ bond map
    xi_lookup = {}
    for k, val in summary["bond_xi_kHz"].items():
        u_s, v_s = k.replace("Q", "").split("-")
        u, v = int(u_s), int(v_s)
        xi_lookup[(min(u, v), max(u, v))] = val

    # Highlight tested triads and parasitic ZZ bonds
    role_colors = {
        "exp1_bridge": "#38bdf8",
        "exp1_bridge_plus_exp2_cz": "#f59e0b",
        "exp1_bridge_ram10": "#38bdf8",
        "exp2_cz_overshoot": "#ef4444",
        "clean_control": "#10b981",
    }

    cmap = plt.cm.plasma
    for t in meta["triads_p1"]:
        a, b, c = t["nodes"]
        col = role_colors.get(t["role"], "#94a3b8")
        for u, v in [(a, b), (b, c)]:
            edge_key = (min(u, v), max(u, v))
            xi = xi_lookup.get(edge_key, None)
            if xi is not None:
                lw = 2.5 + xi * 1.15
                ecol = "#475569" if xi < 0.2 else cmap(min(1.0, (xi - 1.5) / 3.0))
            else:
                lw = 2.6
                ecol = col
            axW.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
                     color=ecol, linewidth=lw, alpha=0.95, zorder=3, solid_capstyle="round")

        for idx_n, q in enumerate([a, b, c]):
            is_mid = (idx_n == 1)
            axW.scatter([pos[q][0]], [pos[q][1]],
                        s=145 if is_mid else 95,
                        color=col if is_mid else "#0f172a",
                        edgecolors=col, linewidths=2.2, zorder=4)
            axW.text(pos[q][0], pos[q][1], str(q), ha="center", va="center",
                     fontsize=6.5 if is_mid else 6.0, fontweight="bold",
                     color="#0b1120" if is_mid else "#f8fafc", zorder=5)

    # Clean non-overlapping triad annotations anchored in open lattice regions
    triad_notes = {
        "ghost_Q005_007": ("Q005–006–007–008–009\nDouble Ghost Bridge\nξ = 3.0–3.6 kHz", (0.0, 1.75)),
        "ghost_Q087_107": ("Q087–097–107\nGhost Bridge\nξ = 3.4–3.6 kHz", (2.2, 0.45)),
        "ghost_Q110_112": ("Q110–111–112\nBridge + Exp #2 Site\nξ = 4.06 kHz (+20σ)", (2.85, 0.55)),
        "ghost_Q131_151": ("Q131–138–151\nRam10 Bridge\nξ = 3.2–3.4 kHz", (-2.9, -0.45)),
        "cz_defect_Q029": ("Q028–029–030\nQ029 HOT (32% @ 0 CZ)\nT₂ collapsed", (-0.6, -2.0)),
        "cz_defect_Q102": ("Q101–102–103\nQ102 HOT (12% @ 0 CZ)\nT₂ collapsed", (-1.1, 1.75)),
        "clean_ctrl_1":   ("Q000–001–002 (Ctrl 1)\nQ001–002 ENTANGLED!\nW_sym=1.341 (+10σ, 0 CZ)", (-0.5, 1.75)),
        "clean_ctrl_2":   ("Q012–011–018 (Ctrl 2)\nξ = 2.4–3.4 kHz", (1.65, 1.75)),
    }
    p1_lookup = {t["name"]: t["nodes"] for t in meta["triads_p1"]}
    all_px = [p[0] for p in pos.values()]
    all_py = [p[1] for p in pos.values()]
    x_span = max(all_px) - min(all_px)
    y_span = max(all_py) - min(all_py)

    for name, (txt, (dx, dy)) in triad_notes.items():
        nodes = p1_lookup[name]
        cx = np.mean([pos[q][0] for q in nodes])
        cy = np.mean([pos[q][1] for q in nodes])
        if name == "ghost_Q005_007":
            cx = np.mean([pos[q][0] for q in [5, 6, 7, 8, 9]])
            cy = np.mean([pos[q][1] for q in [5, 6, 7, 8, 9]])
        ec = "#ef4444" if "cz_defect" in name else ("#f59e0b" if "110" in name else ("#10b981" if "ctrl" in name else "#38bdf8"))
        axW.annotate(
            txt, xy=(cx, cy), xytext=(cx + dx * (x_span * 0.085), cy + dy * (y_span * 0.085)),
            ha="center", va="center", fontsize=7.6, color="#f8fafc",
            bbox=dict(boxstyle="round,pad=0.28", fc="#0b1120", ec=ec, lw=1.0, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color=ec, lw=1.1, shrinkA=2, shrinkB=8),
            zorder=6,
        )

    # Colorbar inset for parasitic ZZ coupling frequency xi (kHz)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=1.5, vmax=4.5))
    sm.set_array([])
    cax = axW.inset_axes([0.62, 0.055, 0.34, 0.025])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("Parasitic ZZ Frequency ξ (kHz)", fontsize=7.8, color="#e2e8f0", labelpad=3)
    cb.ax.tick_params(colors="#cbd5e1", labelsize=7.3)
    cb.outline.set_edgecolor("#475569")

    axW.set_xlim(min(all_px) - x_span * 0.16, max(all_px) + x_span * 0.22)
    axW.set_ylim(min(all_py) - y_span * 0.20, max(all_py) + y_span * 0.23)
    axW.set_aspect("equal")
    axW.set_xticks([])
    axW.set_yticks([])
    for sp in axW.spines.values():
        sp.set_color("#334155")
    axW.set_title("A. 156-Qubit ibm_marrakesh Autopsy Map (Bond Color/Width = Zero-Gate Parasitic ZZ ξ)", fontsize=11.2, color="#f8fafc", pad=10)

    legend_elems = [
        Line2D([0], [0], marker="o", color="w", label="Exp #1 Ghost Bridge Triad", markerfacecolor="#38bdf8", markeredgecolor="#38bdf8", markersize=8),
        Line2D([0], [0], marker="o", color="w", label="Bridge + Exp #2 Site (Q111)", markerfacecolor="#f59e0b", markeredgecolor="#f59e0b", markersize=8),
        Line2D([0], [0], marker="o", color="w", label="Exp #2 Hot/Degraded Site (Q029, Q102)", markerfacecolor="#ef4444", markeredgecolor="#ef4444", markersize=8),
        Line2D([0], [0], marker="o", color="w", label="Clean Control Triad", markerfacecolor="#10b981", markeredgecolor="#10b981", markersize=8),
    ]
    axW.legend(handles=legend_elems, loc="lower left", fontsize=7.8, facecolor="#0b1120", edgecolor="#334155", framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel B (Right): Exp #1 -> Exp #4 Idle |0> Relaxation Proof
    # ------------------------------------------------------------------
    axR = fig.add_subplot(gs[0, 1])
    style_ax(axR)

    stages = [
        "Exp #1\nzero_0us\n(earlier)",
        "Exp #4\nX·X (0 CZ)\n0 µs wait",
        "Exp #4\nIdle |0⟩\n30 µs wait",
        "Exp #4\nIdle |0⟩\n80 µs wait",
    ]
    p3_map = {r["qubit"]: r for r in summary["phase3"]}
    series = [
        (29,  "Q029 (Exp #2 TV=0.617) — 100× Hot Breakdown", "#ef4444", "o", 2.8),
        (102, "Q102 (Exp #2 TV=0.553) — 120× Hot Breakdown", "#f97316", "s", 2.6),
        (111, "Q111 (Exp #2 TV=0.695) — Stays Cold in |0⟩", "#f59e0b", "^", 2.2),
        (8,   "Q008 (Ghost Bridge Middle) — Healthy Control", "#38bdf8", "D", 1.8),
        (97,  "Q097 (Ghost Bridge Middle) — Healthy Control", "#a855f7", "v", 1.8),
        (1,   "Q001 (Clean Ctrl 1 Middle) — Healthy Control", "#10b981", "P", 1.8),
    ]
    xs_r = np.arange(len(stages))
    for q, lbl, col, mk, lw in series:
        r = p3_map[q]
        y_pts = [
            r["exp1_zero_0us"],
            r["P1_flip_0"],
            r["idle_30us_B0"],
            0.5 * (r["idle_80us_NNN_XX"] + r["idle_80us_NNN_YZ"]),
        ]
        axR.plot(xs_r, y_pts, marker=mk, color=col, linewidth=lw, markersize=7.5, label=lbl)
        if q in (29, 102):
            for idx_p, (xi_p, yi_p) in enumerate(zip(xs_r, y_pts)):
                if idx_p == 0:
                    continue
                axR.text(xi_p, yi_p + 0.014, f"{yi_p:.3f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=col)

    axR.text(0.0, 0.044, "Exp #1 clean:\nQ029=0.003\nQ102=0.001", ha="center", va="bottom", fontsize=7.6, color="#cbd5e1",
             bbox=dict(boxstyle="round,pad=0.22", fc="#0f172a", ec="#475569", lw=0.8))

    axR.annotate(
        "Relaxation slope (0.380 → 0.320 → 0.286)\nproves genuine un-gated excited population\n+ failed reset (NOT isolated CZ |2⟩ leakage!)",
        xy=(2.35, 0.302), xytext=(1.75, 0.215),
        ha="center", fontsize=8.3, color="#fecaca",
        bbox=dict(boxstyle="round,pad=0.35", fc="#450a0a", ec="#ef4444", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#fca5a5", lw=1.2),
    )

    axR.set_xticks(xs_r)
    axR.set_xticklabels(stages, fontsize=9.0)
    axR.set_ylabel("Measured P(1) When Prepared in |0⟩ (0 CZ Gates)", fontsize=10)
    axR.set_xlim(-0.32, 3.28)
    axR.set_ylim(-0.018, 0.525)
    axR.set_title("B. Solving Q029 & Q102: Un-Gated Excitation Surge (Exp #1 → Exp #4)", fontsize=11.2, color="#f8fafc", pad=10)
    axR.legend(loc="upper right", fontsize=8.0, facecolor="#0f172a", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def generate_circuit_snapshots(circuit_dir: Path) -> None:
    """Build clean 3-qubit representative circuits for Phases 1, 2, and 3 and export PNG + TXT + QASM3."""
    # Phase 1: Ghost-Bridge Relay Switch (B = |+>, 30 us delay, 0 CZs)
    qc1 = QuantumCircuit(3, 3, name="Phase1_RelaySwitch")
    qc1.h(0)
    qc1.h(1)
    qc1.h(2)
    qc1.barrier()
    qc1.delay(30, [0, 1, 2], unit="us")
    qc1.barrier()
    qc1.h(0)
    qc1.h(2)
    qc1.measure([0, 1, 2], [0, 1, 2])

    # Phase 2: Zero-Gate Hahn-Echo Entanglement Witness (40 us, YZY, 0 CZs)
    qc2 = QuantumCircuit(3, 3, name="Phase2_ZeroGateWitness_YZY")
    qc2.h([0, 1, 2])
    qc2.barrier()
    qc2.delay(20, [0, 1, 2], unit="us")
    qc2.barrier()
    qc2.x([0, 1, 2])
    qc2.barrier()
    qc2.delay(20, [0, 1, 2], unit="us")
    qc2.barrier()
    qc2.sdg(0); qc2.h(0)
    qc2.sdg(2); qc2.h(2)
    qc2.measure([0, 1, 2], [0, 1, 2])

    # Phase 3: T1-Immune |2>-Leakage Trap (representative 4 CZs shown for clarity; live uses 0/12/24)
    qc3 = QuantumCircuit(2, 2, name="Phase3_LeakageTrap_Flip")
    qc3.x([0, 1])
    qc3.barrier()
    for _ in range(4):
        qc3.cz(0, 1)
        qc3.barrier()
    qc3.x([0, 1])
    qc3.barrier()
    qc3.measure([0, 1], [0, 1])

    # Export ASCII text & OpenQASM 3
    txt_content = (
        "=== PHASE 1: GHOST-BRIDGE RELAY SWITCH (B=+|Z, 30 us, 0 CZs) ===\n"
        + str(qc1.draw(output="text"))
        + "\n\n=== PHASE 2: ZERO-GATE HAHN-ECHO WITNESS (40 us, YZY, 0 CZs) ===\n"
        + str(qc2.draw(output="text"))
        + "\n\n=== PHASE 3: T1-IMMUNE |2>-LEAKAGE SUM-RULE TRAP (4 CZ schematic; live runs 0/12/24 CZs) ===\n"
        + str(qc3.draw(output="text"))
        + "\n"
    )
    (circuit_dir / "dark_physics_autopsy_circuits.txt").write_text(txt_content, encoding="utf-8")
    (circuit_dir / "dark_physics_phase2_witness_3q.qasm").write_text(qasm3_dumps(qc2), encoding="utf-8")

    # Render clean 3-panel matplotlib schematic
    fig, axes = plt.subplots(3, 1, figsize=(14.5, 9.6), facecolor="#ffffff")
    titles = [
        "Phase 1 — Ghost-Bridge Relay Switch (0 CZ Gates, 30 µs Idle: B = |0⟩, |1⟩, |+⟩_Z, |+⟩_X, or B-Echo)",
        "Phase 2 — Zero-Gate Hahn-Echo Entanglement Witness (0 CZ Gates, 40 µs / 80 µs: XXX, YZY, ZYZ)",
        "Phase 3 — T₁-Immune |2⟩-State Leakage Sum-Rule Trap (|11⟩ → (CZ)²ᵏ with k ∈ {0, 6, 12} → Optional X-Flip; 4 CZ Shown)",
    ]
    styles = [
        {"name": "iqp", "fontsize": 8.0, "subfontsize": 5.2},
        {"name": "iqp", "fontsize": 10.5, "subfontsize": 7.5},
        {"name": "iqp", "fontsize": 11.0, "subfontsize": 8.0},
    ]
    for ax, qc, title, st in zip(axes, [qc1, qc2, qc3], titles, styles):
        qc.draw(output="mpl", ax=ax, fold=-1, style=st)
        ax.set_title(title, fontsize=11.0, fontweight="bold", color="#0f172a", pad=8)

    # Strip any Qiskit Global Phase text collisions
    for txt in list(fig.texts):
        if "Global Phase" in txt.get_text():
            txt.set_visible(False)
    for ax in axes:
        for txt in list(ax.texts):
            if "Global Phase" in txt.get_text():
                txt.set_visible(False)

    fig.suptitle(
        "Experiment #4: Dark-Physics Autopsy — Representative 3-Phase Circuit Schematics (ibm_marrakesh)",
        fontsize=13.0, fontweight="bold", color="#0f172a", y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(circuit_dir / "dark_physics_autopsy_circuits.png", dpi=200, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    npz_path, meta_path, out_dir, circuit_dir = resolve_paths()
    data = np.load(npz_path)
    with open(meta_path, "r", encoding="utf-8") as f:
        meta = json.load(f)

    summary = compute_all_metrics(data, meta)
    summary_path = out_dir / "marrakesh_dark_physics_summary.json"
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    overview_png = out_dir / "marrakesh_dark_physics_overview.png"
    wafer_png = out_dir / "marrakesh_dark_physics_wafer_and_decay.png"
    plot_overview_dashboard(summary, overview_png)
    plot_wafer_and_decay(summary, meta, wafer_png)
    generate_circuit_snapshots(circuit_dir)

    print(f"Saved summary:  {summary_path}")
    print(f"Saved overview: {overview_png}")
    print(f"Saved wafer:    {wafer_png}")
    print(f"Saved circuits: {circuit_dir / 'dark_physics_autopsy_circuits.png'}")


if __name__ == "__main__":
    main()
