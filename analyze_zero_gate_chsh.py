"""Offline forensics analysis, publication figures, and circuit snapshot for
Experiment #4B: Zero-Gate XY8 CHSH Moonshot & +28.7σ Bell Entanglement on ibm_marrakesh (0s QPU).

Reads:
    marrakesh_zero_gate_chsh_raw.npz   (or data/marrakesh_zero_gate_chsh_raw.npz)
    marrakesh_zero_gate_chsh_meta.json (or data/marrakesh_zero_gate_chsh_meta.json)

Generates:
    - marrakesh_zero_gate_xy8_chsh.png          (4-panel XY8 Bell fidelity, pi/2 rotation, CHSH ceiling, Q111 timeline)
    - marrakesh_zero_gate_chsh_summary.json     (complete machine-readable tensor & witness summary)
    - circuits/zero_gate_xy8_chsh_circuit.png   (representative 2-qubit XY8 Y-Z CHSH schematic)
    - circuits/zero_gate_xy8_chsh_circuit.txt   (ASCII schematic)
    - circuits/zero_gate_xy8_chsh_A0B0.qasm     (OpenQASM 3 export)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit
from qiskit.qasm3 import dumps as qasm3_dumps

ROOT = Path(__file__).resolve().parent
XY8_SEQ = ["X", "Y", "X", "Y", "Y", "X", "Y", "X"]

# Verified Exp #4 benchmarks for Panel A comparison & Q111 4-job timeline
EXP4_BENCHMARKS = {
    "Q001-Q002_40us": {"xx": 0.620, "tyz": 0.349, "tzy": 0.372, "w_sym": 1.341, "se_w": 0.034, "f_bell": 0.585, "sigma": 10.0},
    "Q000-Q001_40us": {"xx": 0.087, "tyz": 0.018, "tzy": 0.097, "w_sym": 0.201, "se_w": 0.038, "f_bell": 0.300, "sigma": -20.9},
}


def resolve_paths() -> tuple[Path, Path, Path, Path]:
    if (ROOT / "data" / "marrakesh_zero_gate_chsh_raw.npz").exists():
        data_dir = ROOT / "data"
        out_dir = ROOT / "results"
    else:
        data_dir = ROOT
        out_dir = ROOT
    circuit_dir = out_dir / "circuits"
    out_dir.mkdir(parents=True, exist_ok=True)
    circuit_dir.mkdir(parents=True, exist_ok=True)
    return (
        data_dir / "marrakesh_zero_gate_chsh_raw.npz",
        data_dir / "marrakesh_zero_gate_chsh_meta.json",
        out_dir,
        circuit_dir,
    )


def zval(bits: np.ndarray) -> np.ndarray:
    return 1.0 - 2.0 * bits.astype(np.float64)


def compute_summary(data: np.lib.npyio.NpzFile, meta: dict) -> dict:
    shots = int(meta["shots"])
    settings = ["A0B0", "A0B1", "A1B0", "A1B1", "XX"]
    results_by_delay = {}

    for d_key, t_us in meta["actual_delays_us"].items():
        rows = []
        for p in meta["target_pairs"]:
            name, a, b = p["name"], int(p["a"]), int(p["b"])
            E, SE, ma, mb, p1_a, p1_b = {}, {}, {}, {}, {}, {}
            for s in settings:
                mat = data[f"xy8_t{d_key}_{s}"]
                za, zb = zval(mat[:, a]), zval(mat[:, b])
                prod = za * zb
                E[s] = float(prod.mean())
                SE[s] = float(prod.std(ddof=1) / np.sqrt(shots))
                ma[s], mb[s] = float(za.mean()), float(zb.mean())
                p1_a[s], p1_b[s] = float(mat[:, a].mean()), float(mat[:, b].mean())

            S_val = E["A0B0"] + E["A0B1"] + E["A1B0"] - E["A1B1"]
            se_S = float(np.sqrt(SE["A0B0"]**2 + SE["A0B1"]**2 + SE["A1B0"]**2 + SE["A1B1"]**2))
            t_xx = E["XX"]
            t_yz = (E["A0B0"] + E["A0B1"]) / np.sqrt(2.0)
            t_yy = (E["A0B0"] - E["A0B1"]) / np.sqrt(2.0)
            t_zz = (E["A1B0"] + E["A1B1"]) / np.sqrt(2.0)
            t_zy = (E["A1B0"] - E["A1B1"]) / np.sqrt(2.0)
            se_tyz = float(np.hypot(SE["A0B0"], SE["A0B1"]) / np.sqrt(2.0))
            se_tzy = float(np.hypot(SE["A1B0"], SE["A1B1"]) / np.sqrt(2.0))

            T_mat = np.array([[t_xx, 0.0, 0.0], [0.0, t_yy, t_yz], [0.0, t_zy, t_zz]])
            svals = np.linalg.svd(T_mat, compute_uv=False)
            s_horodecki = float(2.0 * np.sqrt(svals[0]**2 + svals[1]**2))

            w_sym = t_xx + abs(S_val) / np.sqrt(2.0)
            se_w = float(np.sqrt(SE["XX"]**2 + (se_S / np.sqrt(2.0))**2))
            f_bell = 0.25 * (1.0 + w_sym)
            se_f = 0.25 * se_w
            sig_ent = (w_sym - 1.0) / se_w
            sig_chsh = (abs(S_val) - 2.0) / se_S

            conn_xx = t_xx - ma["XX"] * mb["XX"]
            nonlocal_frac = abs(conn_xx) / abs(t_xx) if abs(t_xx) > 0.05 else 0.0

            rows.append({
                "name": name, "bond": f"Q{a:03d}-Q{b:03d}", "a": a, "b": b,
                "E": E, "SE": SE,
                "S": float(S_val), "abs_S": float(abs(S_val)), "se_S": se_S, "sigma_chsh": float(sig_chsh),
                "horodecki_S_max": s_horodecki, "singular_values": [float(x) for x in svals],
                "T_xx": t_xx, "T_yz": float(t_yz), "se_Tyz": se_tyz,
                "T_zy": float(t_zy), "se_Tzy": se_tzy,
                "T_yy": float(t_yy), "T_zz": float(t_zz),
                "W_sym": float(w_sym), "se_W_sym": se_w,
                "F_bell": float(f_bell), "se_F_bell": float(se_f), "sigma_ent": float(sig_ent),
                "marg_Xa": ma["XX"], "marg_Xb": mb["XX"], "conn_XX": float(conn_xx),
                "nonlocal_XX_fraction": float(nonlocal_frac),
                "p1_a": p1_a, "p1_b": p1_b,
            })
        results_by_delay[f"{d_key}us"] = {"actual_delay_us": float(t_us), "pairs": rows}

    # Exact 4-job Q111 live failure timeline (verified across Exp #1, #2, #4, #4B)
    r111_76 = [r for r in results_by_delay["76us"]["pairs"] if r["a"] == 111][0]
    r111_100 = [r for r in results_by_delay["100us"]["pairs"] if r["a"] == 111][0]
    q111_timeline = [
        {"stage": "Exp #1\n14:07 UTC\n(Seismograph)", "job_id": "dc7d6dls2omc738jf94g",
         "p1_zero": 0.0259, "p1_one": 0.9712, "contrast": 0.9453, "note": "Healthy (94.5% vis)\nCenter of Q110-111-112"},
        {"stage": "Exp #2\n15:37 UTC\n(False Vacuum)", "job_id": "dc7ej76q4uuc73ad4ltg",
         "p1_zero": None, "p1_one": None, "tv_overshoot": 0.695, "note": "#1 worst CZ site\nTV = 0.695 (>0.50)"},
        {"stage": "Exp #4\n16:49 UTC\n(Autopsy)", "job_id": "dc7fl62nj2vs73dodmj0",
         "p1_zero": 0.0288, "p1_one": 0.9155, "contrast": 0.8867, "note": "Slipping (88.7% vis)\nStill 4.06 kHz (+20σ)"},
        {"stage": "Exp #4B\n17:34 UTC\n(XY8 Moonshot)", "job_id": meta["job_id"],
         "p1_X": r111_76["p1_a"]["XX"], "p1_Y": r111_76["p1_a"]["A0B0"], "p1_Z": r111_76["p1_a"]["A1B0"],
         "p1_Z_100": r111_100["p1_a"]["A1B0"], "q112_X_76": r111_76["marg_Xb"], "q112_X_100": r111_100["marg_Xb"],
         "contrast": 1.0 - r111_76["p1_a"]["XX"], "note": "STUCK AT '1' (99.6–99.95%)\nQ112 still alive!"},
    ]

    return {
        "experiment": meta["experiment"],
        "backend": meta["backend"],
        "job_id": meta["job_id"],
        "timestamp_utc": meta["timestamp_utc"],
        "shots": shots,
        "xy8_sequence": meta["xy8_sequence"],
        "usage": meta["usage"],
        "delays": results_by_delay,
        "q111_failure_timeline": q111_timeline,
    }


def style_ax(ax, bg="#111827"):
    ax.set_facecolor(bg)
    ax.tick_params(colors="#d1d5db", labelsize=9.3)
    for spine in ax.spines.values():
        spine.set_color("#374151")
        spine.set_linewidth(0.9)
    ax.grid(True, color="#1f2937", linestyle="--", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)


def plot_xy8_dashboard(summary: dict, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(19.5, 13.0), facecolor="#0b1120")
    gs = fig.add_gridspec(2, 2, hspace=0.33, wspace=0.22, left=0.082, right=0.975, top=0.895, bottom=0.07)

    fig.suptitle(
        "Experiment #4B: Zero-Gate XY8 CHSH Moonshot on ibm_marrakesh (Job dc7ga1ls2omc738jk5tg · 10 Circuits × 4,096 Shots · 0 CZ Gates)",
        fontsize=15.0, fontweight="bold", color="#f8fafc", y=0.963,
    )
    fig.text(
        0.5, 0.931,
        "+28.7σ Zero-Gate Bell Entanglement on Q002–Q003 (F_Bell = 0.672)  |  Full π/2 Bell Rotation on Q106–Q107 (99.8% Non-Local)  |  Heron r2 Ceiling |S| = 1.585  |  Q111 Flatlined Live",
        ha="center", fontsize=10.0, color="#93c5fd",
    )

    p76 = {r["bond"]: r for r in summary["delays"]["76us"]["pairs"]}
    p100 = {r["bond"]: r for r in summary["delays"]["100us"]["pairs"]}

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Zero-Gate Bell-State Fidelity Leaderboard
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)

    entries_a = [
        ("Q002–Q003\nXY8 75.8 µs (#1)", p76["Q002-Q003"]["T_xx"], p76["Q002-Q003"]["T_yz"], p76["Q002-Q003"]["T_zy"], p76["Q002-Q003"]["W_sym"], p76["Q002-Q003"]["se_W_sym"], p76["Q002-Q003"]["F_bell"], p76["Q002-Q003"]["sigma_ent"]),
        ("Q002–Q003\nXY8 100.4 µs",     p100["Q002-Q003"]["T_xx"], p100["Q002-Q003"]["T_yz"], p100["Q002-Q003"]["T_zy"], p100["Q002-Q003"]["W_sym"], p100["Q002-Q003"]["se_W_sym"], p100["Q002-Q003"]["F_bell"], p100["Q002-Q003"]["sigma_ent"]),
        ("Q106–Q107\nXY8 75.8 µs (#4)", p76["Q106-Q107"]["T_xx"], p76["Q106-Q107"]["T_yz"], p76["Q106-Q107"]["T_zy"], p76["Q106-Q107"]["W_sym"], p76["Q106-Q107"]["se_W_sym"], p76["Q106-Q107"]["F_bell"], p76["Q106-Q107"]["sigma_ent"]),
        ("Q005–Q006\nXY8 75.8 µs (#2)", p76["Q005-Q006"]["T_xx"], p76["Q005-Q006"]["T_yz"], p76["Q005-Q006"]["T_zy"], p76["Q005-Q006"]["W_sym"], p76["Q005-Q006"]["se_W_sym"], p76["Q005-Q006"]["F_bell"], p76["Q005-Q006"]["sigma_ent"]),
        ("Q106–Q107\nXY8 100.4 µs",     p100["Q106-Q107"]["T_xx"], p100["Q106-Q107"]["T_yz"], p100["Q106-Q107"]["T_zy"], p100["Q106-Q107"]["W_sym"], p100["Q106-Q107"]["se_W_sym"], p100["Q106-Q107"]["F_bell"], p100["Q106-Q107"]["sigma_ent"]),
        ("Q005–Q006\nXY8 100.4 µs",     p100["Q005-Q006"]["T_xx"], p100["Q005-Q006"]["T_yz"], p100["Q005-Q006"]["T_zy"], p100["Q005-Q006"]["W_sym"], p100["Q005-Q006"]["se_W_sym"], p100["Q005-Q006"]["F_bell"], p100["Q005-Q006"]["sigma_ent"]),
        ("Q001–Q002\nExp #4 Echo 40 µs", EXP4_BENCHMARKS["Q001-Q002_40us"]["xx"], EXP4_BENCHMARKS["Q001-Q002_40us"]["tyz"], EXP4_BENCHMARKS["Q001-Q002_40us"]["tzy"], EXP4_BENCHMARKS["Q001-Q002_40us"]["w_sym"], EXP4_BENCHMARKS["Q001-Q002_40us"]["se_w"], EXP4_BENCHMARKS["Q001-Q002_40us"]["f_bell"], EXP4_BENCHMARKS["Q001-Q002_40us"]["sigma"]),
        ("Q000–Q001\nExp #4 Cold Ctrl",  EXP4_BENCHMARKS["Q000-Q001_40us"]["xx"], EXP4_BENCHMARKS["Q000-Q001_40us"]["tyz"], EXP4_BENCHMARKS["Q000-Q001_40us"]["tzy"], EXP4_BENCHMARKS["Q000-Q001_40us"]["w_sym"], EXP4_BENCHMARKS["Q000-Q001_40us"]["se_w"], EXP4_BENCHMARKS["Q000-Q001_40us"]["f_bell"], EXP4_BENCHMARKS["Q000-Q001_40us"]["sigma"]),
    ]
    ya = np.arange(len(entries_a))
    xx_a = np.array([e[1] for e in entries_a])
    yz_a = np.array([e[2] for e in entries_a])
    zy_a = np.array([e[3] for e in entries_a])
    w_a = np.array([e[4] for e in entries_a])
    se_a = np.array([e[5] for e in entries_a])

    axA.barh(ya, xx_a, height=0.62, color="#0ea5e9", edgecolor="#0f172a", label="⟨X_A X_B⟩ stabilizer")
    axA.barh(ya, yz_a, left=xx_a, height=0.62, color="#a855f7", edgecolor="#0f172a", label="T_yz = (E₀₀ + E₀₁)/√2")
    axA.barh(ya, zy_a, left=xx_a + yz_a, height=0.62, color="#10b981", edgecolor="#0f172a",
             xerr=se_a, error_kw=dict(ecolor="#f8fafc", elinewidth=1.2, capsize=2.8),
             label="T_zy = (E₁₀ − E₁₁)/√2  (W_sym = sum)")
    axA.axvline(1.0, color="#ef4444", linestyle="--", linewidth=2.2, label="Separability Limit: W_sym = 1.000 (F_Bell = 0.500)")
    axA.axvspan(1.0, 2.38, color="#10b981", alpha=0.08)

    for idx, e in enumerate(entries_a):
        sig = e[7]
        col = "#fde047" if sig >= 20 else ("#6ee7b7" if sig >= 10 else "#cbd5e1")
        axA.text(e[4] + e[5] + 0.025, idx, f"W={e[4]:.3f} | F={e[6]:.3f} ({sig:+.1f}σ)",
                 va="center", fontsize=8.0, fontweight="bold" if sig >= 14 else "normal", color=col)

    axA.set_yticks(ya)
    axA.set_yticklabels([e[0] for e in entries_a], fontsize=8.0)
    axA.invert_yaxis()
    axA.set_xlim(0, 2.38)
    axA.set_xlabel("3-Stabilizer Bell Witness W_sym = ⟨XX⟩ + |S|/√2   [0 CZ Gates]", fontsize=9.8)
    axA.set_title("A. Zero-Gate XY8 Bell Entanglement Shatters Exp #4 Record Across All 3 Top Couplers", fontsize=11.0, color="#f8fafc", pad=10)
    axA.legend(loc="lower right", fontsize=7.6, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Full pi/2 Bell Rotation — Local Collapse vs Joint conn<XX>
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)

    groups = [
        ("Q002–Q003\n75.8 µs", p76["Q002-Q003"]),
        ("Q002–Q003\n100.4 µs", p100["Q002-Q003"]),
        ("Q106–Q107\n75.8 µs", p76["Q106-Q107"]),
        ("Q106–Q107\n100.4 µs\n(FULL π/2!)", p100["Q106-Q107"]),
        ("Q005–Q006\n75.8 µs", p76["Q005-Q006"]),
        ("Q005–Q006\n100.4 µs", p100["Q005-Q006"]),
    ]
    xb = np.arange(len(groups))
    bw = 0.24
    xa_v = [g[1]["marg_Xa"] for g in groups]
    xb_v = [g[1]["marg_Xb"] for g in groups]
    cxx_v = [g[1]["conn_XX"] for g in groups]

    axB.axhline(0, color="#94a3b8", linewidth=0.9)
    axB.bar(xb - bw, xa_v, width=bw, color="#38bdf8", edgecolor="#0f172a", label="Single-qubit local ⟨X_A⟩ (shrinks as cos θ)")
    axB.bar(xb, xb_v, width=bw, color="#818cf8", edgecolor="#0f172a", label="Single-qubit local ⟨X_B⟩ (shrinks as cos θ)")
    axB.bar(xb + bw, cxx_v, width=bw, color="#10b981", edgecolor="#0f172a", label="Non-local connected conn⟨X_A X_B⟩ = ⟨XX⟩ − ⟨X_A⟩⟨X_B⟩")

    # Callout highlighting Q106-Q107 at 100.4 us (full pi/2 rotation!)
    axB.annotate(
        "FULL π/2 BELL ROTATION (0 CZs!)\n⟨X₁₀₆⟩ = −0.023, ⟨X₁₀₇⟩ = −0.027\nYet conn⟨XX⟩ = +0.400 (+26σ)!\n99.8% of X-coherence is strictly non-local!",
        xy=(3 + bw, 0.400), xytext=(3.85, 0.62),
        ha="center", fontsize=8.0, fontweight="bold", color="#fef3c7",
        bbox=dict(boxstyle="round,pad=0.32", fc="#422006", ec="#f59e0b", lw=1.1),
        arrowprops=dict(arrowstyle="->", color="#fbbf24", lw=1.2),
    )
    axB.annotate("conn⟨XX⟩=+0.473\n(+35σ)", xy=(1 + bw, 0.473), xytext=(1.65, 0.555),
                 ha="center", fontsize=7.9, fontweight="bold", color="#6ee7b7",
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.0))

    axB.set_xticks(xb)
    axB.set_xticklabels([g[0] for g in groups], fontsize=8.2)
    axB.set_ylabel("X-Basis Expectation / Connected Correlator", fontsize=9.8)
    axB.set_ylim(-0.08, 0.76)
    axB.set_title("B. Textbook Passive Bell Formation: Local Bloch Vectors Collapse While conn⟨XX⟩ Surges", fontsize=11.0, color="#f8fafc", pad=10)
    axB.legend(loc="upper left", fontsize=7.8, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Heron r2 Werner-Regime CHSH Ceiling & Tensor Purity
    # ------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)

    c_labels = [
        "Q002–Q003\n75.8 µs", "Q002–Q003\n100.4 µs",
        "Q106–Q107\n75.8 µs", "Q106–Q107\n100.4 µs",
        "Q005–Q006\n75.8 µs", "Q005–Q006\n100.4 µs",
    ]
    c_rows = [p76["Q002-Q003"], p100["Q002-Q003"], p76["Q106-Q107"], p100["Q106-Q107"], p76["Q005-Q006"], p100["Q005-Q006"]]
    xc = np.arange(len(c_rows))
    wc = 0.34
    s_meas = [r["abs_S"] for r in c_rows]
    s_se = [r["se_S"] for r in c_rows]
    s_hor = [r["horodecki_S_max"] for r in c_rows]

    axC.axhline(2.0, color="#ef4444", linestyle="--", linewidth=2.2, label="CHSH Classical Bell Bound |S| = 2.000")
    axC.axhspan(2.0, 2.45, color="#ef4444", alpha=0.08)
    axC.bar(xc - wc / 2, s_meas, width=wc, color="#38bdf8", edgecolor="#0f172a",
            yerr=s_se, error_kw=dict(ecolor="#f8fafc", elinewidth=1.1, capsize=2.5),
            label="Measured Y–Z Plane CHSH |S| (±1σ)")
    axC.bar(xc + wc / 2, s_hor, width=wc, color="#a855f7", edgecolor="#0f172a", alpha=0.88,
            label="Horodecki Optimal S_max = 2√(t₁² + t₂²)")

    for i, (sm, sh) in enumerate(zip(s_meas, s_hor)):
        axC.text(i - wc / 2, sm + 0.055, f"{sm:.2f}", ha="center", va="bottom", fontsize=7.8, color="#bae6fd", fontweight="bold")
        axC.text(i + wc / 2, sh + 0.055, f"{sh:.2f}", ha="center", va="bottom", fontsize=7.6, color="#e9d5ff")

    # Inset showing Tensor Purity (T_yz, T_zy vs Null T_yy, T_zz) for Q002-Q003 & Q106-Q107 @ 75.8 us
    insC = axC.inset_axes([0.52, 0.08, 0.45, 0.31], zorder=10)
    style_ax(insC, bg="#0b1325")
    for sp in insC.spines.values():
        sp.set_color("#475569")
        sp.set_linewidth(1.1)
    t_names = ["T_yz", "T_zy", "T_yy", "T_zz"]
    q23_t = [p76["Q002-Q003"]["T_yz"], p76["Q002-Q003"]["T_zy"], p76["Q002-Q003"]["T_yy"], p76["Q002-Q003"]["T_zz"]]
    q67_t = [p76["Q106-Q107"]["T_yz"], p76["Q106-Q107"]["T_zy"], p76["Q106-Q107"]["T_yy"], p76["Q106-Q107"]["T_zz"]]
    xi_c = np.arange(4)
    insC.axhline(0, color="#94a3b8", lw=0.7)
    insC.bar(xi_c - 0.18, q23_t, width=0.34, color="#fde047", label="Q002–003")
    insC.bar(xi_c + 0.18, q67_t, width=0.34, color="#f472b6", label="Q106–107")
    insC.set_xticks(xi_c)
    insC.set_xticklabels(t_names, fontsize=7.6)
    insC.set_ylim(-0.08, 0.72)
    insC.set_title("XY8 Phase Purity @ 75.8 µs (|T_yy|, |T_zz| ≤ 0.02)", fontsize=7.5, color="#a7f3d0", pad=3)
    insC.legend(loc="upper right", fontsize=6.9, facecolor="#0b1325", edgecolor="#334155")

    axC.text(3.75, 2.20, "CHSH Nonlocal Zone (|S| > 2.000)\nUnreached at ~3.4–5.0 kHz Idle ZZ", ha="center", va="center",
             fontsize=8.2, fontweight="bold", color="#fca5a5")
    axC.set_xticks(xc)
    axC.set_xticklabels(c_labels, fontsize=8.3)
    axC.set_ylabel("CHSH Value |S| / Horodecki S_max (0 CZ Gates)", fontsize=9.8)
    axC.set_ylim(0, 2.45)
    axC.set_title("C. Heron r2 Werner-Regime Ceiling: |S|_max = 1.585 (S_Horodecki = 1.637 < 2.000)", fontsize=11.0, color="#f8fafc", pad=10)
    axC.legend(loc="upper left", fontsize=7.8, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Live Forensic Death Timeline of Q111
    # ------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)

    # Plot Q111 P(1) for |0>, |1>, and Exp #4B all-basis measurements across 3.5 hours
    t_hrs = [0.0, 1.50, 2.71, 3.45]  # hours since Exp #1 (14:07, 15:37, 16:49, 17:34 UTC)
    stage_lbls = [
        "Exp #1\n14:07 UTC\n(Seismograph)",
        "Exp #2\n15:37 UTC\n(False Vacuum)",
        "Exp #4\n16:49 UTC\n(Autopsy)",
        "Exp #4B\n17:34 UTC\n(XY8 Moonshot)",
    ]

    # Plot Q111 P(1|prep 0) & P(1|prep 1) at Exp #1, Exp #4, and stuck-at-1 across X/Y/Z at Exp #4B
    axD.plot([0.0, 2.71, 3.45], [0.9712, 0.9155, 0.9995], "o-", color="#38bdf8", lw=2.3, ms=8.0,
             label="Q111 P(1) when prepared in |1⟩ (or Z-meas @ 4B)")
    axD.plot([0.0, 2.71, 3.45], [0.0259, 0.0288, 0.9958], "s-", color="#ef4444", lw=2.6, ms=8.5,
             label="Q111 P(1) when prepared in |0⟩ (or X-meas @ 4B)")
    # Exp #2 TV overshoot point on Q111
    axD.scatter([1.50], [0.695], s=140, marker="D", color="#f59e0b", edgecolors="#f8fafc", lw=1.3, zorder=6,
                label="Exp #2 False Vacuum Overshoot (Q111 TV = 0.695, #1 worst)")
    # Partner Q112 staying alive at Exp #4B
    axD.scatter([3.45, 3.45], [0.3765, 0.4954], s=110, marker="^", color="#10b981", edgecolors="#f8fafc", lw=1.1, zorder=6,
                label="Partner Q112 @ Exp #4B: Alive! (P₁(X)=37.7%, P₁(Y/Z)=49.5%)")

    axD.axhline(0.50, color="#64748b", linestyle=":", linewidth=1.2)
    axD.text(0.06, 0.515, "Depolarizing ceiling (0.50)", fontsize=7.6, color="#94a3b8")

    axD.annotate("Healthy Q111\n94.5% contrast\n(Ghost bridge center)",
                 xy=(0.0, 0.971), xytext=(0.48, 0.80),
                 fontsize=7.8, color="#bae6fd", ha="center",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#0c4a6e", ec="#38bdf8", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.1))
    axD.annotate("Warning Sign (#1 worst)\nBlew past 0.50 floor\n(TV = 0.695)",
                 xy=(1.50, 0.695), xytext=(1.42, 0.30),
                 fontsize=7.8, fontweight="bold", color="#fef3c7", ha="center",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#451a03", ec="#f59e0b", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#f59e0b", lw=1.1))
    axD.annotate("Slipping (88.7%)\nStill 4.06 kHz ZZ\n(W_sym=1.105)",
                 xy=(2.71, 0.916), xytext=(2.25, 0.77),
                 fontsize=7.6, color="#e2e8f0", ha="center",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#1e293b", ec="#64748b", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#94a3b8", lw=1.0))
    axD.annotate("Q111 FLATLINED LIVE!\nStuck at '1' in ALL bases:\nX=99.6%, Y=99.7%, Z=99.95%\n(Readout IQ drift!)",
                 xy=(3.45, 0.996), xytext=(2.68, 0.57),
                 fontsize=7.9, fontweight="bold", color="#fecaca", ha="center",
                 bbox=dict(boxstyle="round,pad=0.3", fc="#450a0a", ec="#ef4444", lw=1.1),
                 arrowprops=dict(arrowstyle="->", color="#fca5a5", lw=1.2))
    axD.annotate("Q112 breathing!\n⟨X₁₁₂⟩ = +0.247",
                 xy=(3.45, 0.3765), xytext=(2.82, 0.25),
                 fontsize=7.8, fontweight="bold", color="#6ee7b7", ha="center",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#064e3b", ec="#10b981", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.1))

    axD.set_xticks(t_hrs)
    axD.set_xticklabels(stage_lbls, fontsize=8.4)
    axD.set_xlim(-0.35, 3.82)
    axD.set_ylim(-0.04, 1.12)
    axD.set_ylabel("Measured P(1) / Flip Rate Across 3.5-Hour Window", fontsize=9.8)
    axD.set_title("D. Live Hardware Forensics: Filming Q111 Die Across 4 Same-Day Jobs (While Q112 Survived)", fontsize=11.0, color="#f8fafc", pad=10)
    axD.legend(loc="lower left", fontsize=7.3, facecolor="#0f172a", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def generate_xy8_circuit_snapshot(circuit_dir: Path) -> None:
    qc = QuantumCircuit(2, 2, name="ZeroGate_XY8_CHSH_A0B0")
    qc.h([0, 1])
    qc.barrier()
    for idx, axis in enumerate(XY8_SEQ):
        wait_us = 4.7 if idx == 0 else 9.5
        qc.delay(wait_us, [0, 1], unit="us")
        if axis == "X":
            qc.x([0, 1])
        else:
            qc.rz(-np.pi / 2, [0, 1])
            qc.x([0, 1])
            qc.rz(np.pi / 2, [0, 1])
    qc.delay(4.7, [0, 1], unit="us")
    qc.barrier()
    qc.rx(np.pi / 2, 0)   # A0 = +Y
    qc.rx(np.pi / 4, 1)   # B0 = (Z + Y)/sqrt(2)
    qc.measure([0, 1], [0, 1])

    (circuit_dir / "zero_gate_xy8_chsh_circuit.txt").write_text(str(qc.draw(output="text")) + "\n", encoding="utf-8")
    (circuit_dir / "zero_gate_xy8_chsh_A0B0.qasm").write_text(qasm3_dumps(qc), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(16.5, 3.8), facecolor="#ffffff")
    qc.draw(output="mpl", ax=ax, fold=-1, style={"name": "iqp", "fontsize": 8.0, "subfontsize": 5.5})
    for txt in list(fig.texts) + list(ax.texts):
        if "Global Phase" in txt.get_text():
            txt.set_visible(False)
    ax.set_title(
        "Experiment #4B — Zero-Gate XY8 Y–Z Plane CHSH Circuit (Setting A0B0, 0 CZ Gates, 8 Native X Pulses/Qubit, t = 75.8 µs)",
        fontsize=11.0, fontweight="bold", color="#0f172a", pad=10,
    )
    fig.tight_layout()
    fig.savefig(circuit_dir / "zero_gate_xy8_chsh_circuit.png", dpi=200, facecolor="#ffffff")
    plt.close(fig)


def main() -> None:
    npz_path, meta_path, out_dir, circuit_dir = resolve_paths()
    data = np.load(npz_path)
    meta = json.loads(meta_path.read_text(encoding="utf-8"))

    summary = compute_summary(data, meta)
    sum_path = out_dir / "marrakesh_zero_gate_chsh_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    fig_path = out_dir / "marrakesh_zero_gate_xy8_chsh.png"
    plot_xy8_dashboard(summary, fig_path)
    generate_xy8_circuit_snapshot(circuit_dir)

    print(f"Saved summary:  {sum_path}")
    print(f"Saved figure:   {fig_path}")
    print(f"Saved circuit:  {circuit_dir / 'zero_gate_xy8_chsh_circuit.png'}")


if __name__ == "__main__":
    main()
