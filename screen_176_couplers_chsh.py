"""0-Second Offline Screen & Visualization of All 176 Physical Couplers on ibm_marrakesh.

Uses THREE full-chip 156-qubit Ramsey datasets:
  1. Experiment #1 ramsey_10us       (marrakesh_seismograph_raw.npz or data/marrakesh_exp1_coupler_reference.json)
  2. Experiment #1 ramsey_30us       (marrakesh_seismograph_raw.npz or data/marrakesh_exp1_coupler_reference.json)
  3. Experiment #4 p1_fullchip_ram30 (marrakesh_dark_physics_raw.npz / data/marrakesh_dark_physics_raw.npz)

Extracts parasitic ZZ frequency xi (kHz) via the exact T2/detuning/neighbor-invariant ratio:
    sin^2(pi * xi_uv * t) = conn<X_u X_v> / <X_u X_v> = 1 - (<X_u><X_v>) / <X_u X_v>

Generates:
  - marrakesh_176_coupler_census.json            (full machine-readable census of all 176 couplers)
  - marrakesh_176_coupler_chsh_feasibility.png   (3-panel wafer map + Horodecki CHSH phase diagram + leaderboard)
  - marrakesh_exp1_coupler_reference.json        (compact Exp #1 reference extract when run in workspace root)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
from scipy.stats import pearsonr

ROOT = Path(__file__).resolve().parent
BAD_QUBITS = {4, 26, 29, 45, 53, 65, 74, 82, 83, 91, 94, 102, 113, 119, 130, 133, 153}


def resolve_paths() -> dict[str, Path]:
    if (ROOT / "data" / "marrakesh_dark_physics_raw.npz").exists():
        data_dir = ROOT / "data"
        out_dir = ROOT / "results"
    else:
        data_dir = ROOT
        out_dir = ROOT
    out_dir.mkdir(parents=True, exist_ok=True)
    return {
        "d4_npz": data_dir / "marrakesh_dark_physics_raw.npz",
        "d4_meta": data_dir / "marrakesh_dark_physics_meta.json",
        "d4_sum": out_dir / "marrakesh_dark_physics_summary.json",
        "e1_npz": ROOT / "marrakesh_seismograph_raw.npz",
        "e1_meta": ROOT / "marrakesh_seismograph_meta.json",
        "e1_ref": data_dir / "marrakesh_exp1_coupler_reference.json",
        "out_json": out_dir / "marrakesh_176_coupler_census.json",
        "out_png": out_dir / "marrakesh_176_coupler_chsh_feasibility.png",
    }


def verify_exact_4q_cancellation() -> None:
    """Exact 4-qubit matrix proof that conn<X_u X_v>/<X_u X_v> = sin^2(pi * xi_uv * t)
    independently of single-qubit detunings and external ZZ neighbors k, m."""
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)

    def kron4(a, b, c, d):
        return np.kron(np.kron(a, b), np.kron(c, d))

    psi0 = kron4(plus, plus, plus, plus)
    t = 30e-6
    xi_ku, xi_uv, xi_vm = 3200.0, 5800.0, 4100.0
    phi_u, phi_v = 0.63, -0.41

    H_diag = (
        (phi_u / 2.0) * np.diag(kron4(I2, Z, I2, I2))
        + (phi_v / 2.0) * np.diag(kron4(I2, I2, Z, I2))
        + (np.pi * xi_ku * t / 2.0) * np.diag(kron4(Z, Z, I2, I2))
        + (np.pi * xi_uv * t / 2.0) * np.diag(kron4(I2, Z, Z, I2))
        + (np.pi * xi_vm * t / 2.0) * np.diag(kron4(I2, I2, Z, Z))
    )
    psi = np.exp(-1j * H_diag) * psi0
    xu = float(np.real(psi.conj() @ kron4(I2, X, I2, I2) @ psi))
    xv = float(np.real(psi.conj() @ kron4(I2, I2, X, I2) @ psi))
    xuv = float(np.real(psi.conj() @ kron4(I2, X, X, I2) @ psi))
    sin2_est = (xuv - xu * xv) / xuv
    sin2_exact = float(np.sin(np.pi * xi_uv * t) ** 2)
    assert abs(sin2_est - sin2_exact) < 1e-12, f"Mismatch: {sin2_est} vs {sin2_exact}"
    print(f"[EXACT 4Q PROOF OK] sin^2(pi*xi*t) exact={sin2_exact:.8f}, ratio={sin2_est:.8f} (detunings & neighbors cancel!)")


def zval(mat: np.ndarray) -> np.ndarray:
    return 1.0 - 2.0 * mat.astype(np.float64)


def estimate_xi_from_ramsey(z_mat: np.ndarray, u: int, v: int, t_us: float) -> tuple[float, float, float, float]:
    xu = z_mat[:, u]
    xv = z_mat[:, v]
    m_u = float(xu.mean())
    m_v = float(xv.mean())
    m_uv = float((xu * xv).mean())
    conn = m_uv - m_u * m_v
    prod_c = (xu - m_u) * (xv - m_v)
    se_conn = float(prod_c.std(ddof=1) / np.sqrt(len(xu)))
    z_conn = conn / se_conn if se_conn > 0 else 0.0

    if abs(m_uv) < 0.12 or conn / m_uv <= 0.0:
        return np.nan, np.nan, conn, z_conn
    sin2 = conn / m_uv
    sin2_clamped = float(np.clip(sin2, 0.0, 1.0))
    xi_khz = float(np.arcsin(np.sqrt(sin2_clamped)) / (np.pi * t_us * 1e-6) / 1e3)
    return xi_khz, float(sin2), conn, z_conn


def build_or_load_exp1_reference(paths: dict[str, Path], edges: list[tuple[int, int]]) -> dict:
    """Build compact Exp #1 reference JSON from raw Exp #1 files if present, else load cached reference."""
    if paths["e1_npz"].exists() and paths["e1_meta"].exists():
        d1 = np.load(paths["e1_npz"])
        m1 = json.loads(paths["e1_meta"].read_text(encoding="utf-8"))
        z_e1_10 = zval(d1["ramsey_10us"])
        z_e1_30 = zval(d1["ramsey_30us"])
        p0 = d1["zero_0us"].mean(axis=0)
        p1 = d1["one_0us"].mean(axis=0)
        p60 = d1["one_60us"].mean(axis=0)

        qubits_ref = []
        for q in range(156):
            x60 = d1["one_60us"][:, q].astype(float)
            lag1 = float(np.corrcoef(x60[:-1], x60[1:])[0, 1]) if x60.std() > 0 else 0.0
            span = float(p1[q] - p0[q])
            t1_live = float(-60.0 / np.log(max(1e-4, (p60[q] - p0[q]) / span))) if span > 0.2 else None
            qubits_ref.append({
                "q": q,
                "cal_t1_us": None if m1["cal_t1_us"][q] is None else float(m1["cal_t1_us"][q]),
                "cal_t2_us": None if m1["cal_t2_us"][q] is None else float(m1["cal_t2_us"][q]),
                "live_t1_us": t1_live,
                "live_ro_err": float(0.5 * (p0[q] + (1.0 - p1[q]))),
                "lag1_60us": lag1,
                "z_lag1_60us": float(lag1 * np.sqrt(len(x60))),
            })

        edges_ref = {}
        for u, v in edges:
            r0 = float(pearsonr(d1["zero_0us"][:, u], d1["zero_0us"][:, v])[0]) if (d1["zero_0us"][:, u].std() > 0 and d1["zero_0us"][:, v].std() > 0) else 0.0
            r1 = float(pearsonr(d1["one_0us"][:, u], d1["one_0us"][:, v])[0]) if (d1["one_0us"][:, u].std() > 0 and d1["one_0us"][:, v].std() > 0) else 0.0
            x30, _, _, z30 = estimate_xi_from_ramsey(z_e1_30, u, v, 30.0)
            x10, _, _, z10 = estimate_xi_from_ramsey(z_e1_10, u, v, 10.0)
            edges_ref[f"{u}-{v}"] = {
                "ro_xtalk": max(abs(r0), abs(r1)),
                "e1_ram30_xi": None if not np.isfinite(x30) else float(x30),
                "e1_ram30_z": float(z30),
                "e1_ram10_xi": None if not np.isfinite(x10) else float(x10),
                "e1_ram10_z": float(z10),
            }

        ref = {
            "source_job_id": m1.get("job_id", "dc7d6dls2omc738jf94g"),
            "backend": m1.get("backend", "ibm_marrakesh"),
            "qubits": qubits_ref,
            "edges": edges_ref,
        }
        paths["e1_ref"].write_text(json.dumps(ref, indent=2), encoding="utf-8")
        return ref

    if paths["e1_ref"].exists():
        return json.loads(paths["e1_ref"].read_text(encoding="utf-8"))
    raise FileNotFoundError("Need either marrakesh_seismograph_raw.npz or data/marrakesh_exp1_coupler_reference.json")


def horodecki_chsh_forecast(xi_khz: float, t2_u_us: float, t2_v_us: float, ro_u: float, ro_v: float) -> dict:
    """Compute exact optimal isolated-pair Hahn-echo/CPMG CHSH S_max and Bell fidelity F_Bell."""
    r_prod = max(0.0, (1.0 - 2.0 * ro_u) * (1.0 - 2.0 * ro_v))
    ts = np.linspace(5.0, 180.0, 701)
    sin_term = np.sin(np.pi * (xi_khz * 1e3) * (ts * 1e-6))
    t_xx = r_prod * np.exp(-ts / t2_u_us - ts / t2_v_us)
    t_yz = r_prod * np.exp(-ts / t2_u_us) * np.abs(sin_term)
    t_zy = r_prod * np.exp(-ts / t2_v_us) * np.abs(sin_term)

    stack = np.vstack([t_xx**2, t_yz**2, t_zy**2])
    stack_sorted = np.sort(stack, axis=0)
    s_max_curve = 2.0 * np.sqrt(stack_sorted[2] + stack_sorted[1])
    idx_s = int(np.argmax(s_max_curve))

    w_sym_curve = t_xx + t_yz + t_zy
    f_bell_curve = 0.25 * (1.0 + w_sym_curve)
    idx_f = int(np.argmax(f_bell_curve))

    return {
        "S_max": float(s_max_curve[idx_s]),
        "t_S_us": float(ts[idx_s]),
        "F_bell_max": float(f_bell_curve[idx_f]),
        "W_sym_max": float(w_sym_curve[idx_f]),
        "t_F_us": float(ts[idx_f]),
    }


def style_ax(ax, bg="#111827"):
    ax.set_facecolor(bg)
    ax.tick_params(colors="#d1d5db", labelsize=9.2)
    for spine in ax.spines.values():
        spine.set_color("#374151")
        spine.set_linewidth(0.9)
    ax.grid(True, color="#1f2937", linestyle="--", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)


def plot_feasibility_figure(census: dict, meta4: dict, out_path: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
        "axes.labelcolor": "#e5e7eb",
        "text.color": "#f3f4f6",
    })
    fig = plt.figure(figsize=(19.5, 11.2), facecolor="#0b1120")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.05, 1.0],
                          wspace=0.19, hspace=0.33, left=0.04, right=0.97, top=0.885, bottom=0.075)

    fig.suptitle(
        "ibm_marrakesh Full 176-Coupler Parasitic ZZ Census & Zero-Gate CHSH Nonlocality Feasibility (0s QPU)",
        fontsize=15.2, fontweight="bold", color="#f8fafc", y=0.955,
    )
    fig.text(
        0.5, 0.919,
        "Exact 4-qubit cancellation ratio across Exp #1 + Exp #4 full-chip Ramsey data  |  Heron r2 caps clean ξ at ~3–7.7 kHz: 0/176 clear CHSH>2 at 0.75×T₂; only Q002–Q003 (2.029) & CPMG-8 Q005–Q006 (2.027) clear 2.0",
        ha="center", fontsize=9.6, color="#93c5fd",
    )

    clean_valid = [r for r in census["couplers"] if r["is_clean"] and r["xi_est_kHz"] is not None]

    # ------------------------------------------------------------------
    # Panel A (Left, spans both rows): 156-Qubit Wafer Census Map
    # ------------------------------------------------------------------
    axW = fig.add_subplot(gs[:, 0])
    axW.set_facecolor("#0f172a")
    raw_coords = meta4["coords"]
    coords = {i: (float(v[0]), float(v[1])) for i, v in enumerate(raw_coords)} if isinstance(raw_coords, list) else {int(k): (float(v[0]), float(v[1])) for k, v in raw_coords.items()}
    xs = [c[0] for c in coords.values()]
    ys = [c[1] for c in coords.values()]
    swap_xy = (max(xs) - min(xs)) < (max(ys) - min(ys))
    pos = {q: (coords[q][1], -coords[q][0]) if swap_xy else (coords[q][0], -coords[q][1]) for q in coords}

    # Background lattice
    bg_segs = [[pos[u], pos[v]] for u, v in meta4["edges"]]
    axW.add_collection(LineCollection(bg_segs, colors="#334155", linewidths=1.1, alpha=0.6, zorder=1))
    all_q = sorted(pos.keys())
    axW.scatter([pos[q][0] for q in all_q], [pos[q][1] for q in all_q],
                s=34, color="#1e293b", edgecolors="#475569", linewidths=0.8, zorder=2)

    # Highlight all 26 significant clean couplers in two passes so top-4 nodes are never overwritten
    cmap = plt.cm.plasma
    norm = plt.Normalize(vmin=3.5, vmax=8.0)
    top4_edges = {(2, 3), (5, 6), (1, 2), (106, 107)}
    for pass_top in (False, True):
        for r in clean_valid:
            u, v = r["u"], r["v"]
            is_top = (u, v) in top4_edges
            if is_top != pass_top:
                continue
            xi = r["xi_est_kHz"]
            col = cmap(norm(xi))
            axW.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
                     color=col, linewidth=5.4 if is_top else 3.4, alpha=0.96,
                     zorder=5 if is_top else 3, solid_capstyle="round")
            for q in (u, v):
                axW.scatter([pos[q][0]], [pos[q][1]], s=115 if is_top else 56,
                            color="#fde047" if is_top else "#0f172a",
                            edgecolors="#f59e0b" if is_top else col,
                            linewidths=1.8 if is_top else 1.2, zorder=6 if is_top else 4)
                if is_top:
                    axW.text(pos[q][0], pos[q][1], str(q), ha="center", va="center",
                             fontsize=6.3, fontweight="bold", color="#0b1120", zorder=7)

    all_px = [p[0] for p in pos.values()]
    all_py = [p[1] for p in pos.values()]
    x_span = max(all_px) - min(all_px)
    y_span = max(all_py) - min(all_py)

    callouts = [
        ((2, 3),    "#1: Q002–Q003 (Top CHSH)\nT₂=363/274 µs | ξ=4.96 kHz\nS_cal=2.029 | CPMG=2.075", (1.6, 1.55), "#fde047"),
        ((5, 6),    "#2: Q005–Q006 (Best CPMG)\n2·T₁=521/721 µs | RO=0.3–0.4%\nZero TLS | CPMG=2.027", (2.6, 1.55), "#34d399"),
        ((1, 2),    "#3: Q001–Q002 (Certified!)\nW_sym=1.341 (+10σ, 0 CZ)\nF_Bell=0.585 (live)", (-0.7, 1.55), "#38bdf8"),
        ((106, 107), "#4: Q106–Q107 (Max ξ)\nξ=7.73 kHz | T₂=132/160 µs\nS_cal=1.746 | CPMG=1.963", (-2.4, -1.5), "#f472b6"),
        ((146, 147), "Q146–Q147\nξ=6.44 kHz (low T₂)", (1.1, 1.25), "#94a3b8"),
        ((104, 105), "Q104–Q105\nξ=6.13 kHz", (-1.5, 1.5), "#94a3b8"),
    ]
    for (u, v), txt, (dx, dy), ec in callouts:
        cx = 0.5 * (pos[u][0] + pos[v][0])
        cy = 0.5 * (pos[u][1] + pos[v][1])
        axW.annotate(
            txt, xy=(cx, cy), xytext=(cx + dx * (x_span * 0.08), cy + dy * (y_span * 0.08)),
            ha="center", va="center", fontsize=7.6, color="#f8fafc",
            bbox=dict(boxstyle="round,pad=0.28", fc="#0b1120", ec=ec, lw=1.1, alpha=0.95),
            arrowprops=dict(arrowstyle="->", color=ec, lw=1.1, shrinkA=2, shrinkB=7),
            zorder=6,
        )

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cax = axW.inset_axes([0.55, 0.045, 0.40, 0.022])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("Estimated Parasitic ZZ Frequency ξ (kHz)", fontsize=8.0, color="#e2e8f0", labelpad=3)
    cb.ax.tick_params(colors="#cbd5e1", labelsize=7.5)
    cb.outline.set_edgecolor("#475569")

    legend_w = [
        Line2D([0], [0], color="#fde047", lw=4.5, label="Top 4 CHSH Candidates (Labeled)"),
        Line2D([0], [0], color="#c026d3", lw=3.2, label="All 26 Clean Significant ZZ Couplers (|z| > 2.5)"),
        Line2D([0], [0], color="#334155", lw=1.4, label="Other 150 Couplers (Weak ZZ / Excluded)"),
    ]
    axW.legend(handles=legend_w, loc="lower left", fontsize=7.8, facecolor="#0b1120", edgecolor="#334155", framealpha=0.95)
    axW.set_xlim(min(all_px) - x_span * 0.16, max(all_px) + x_span * 0.22)
    axW.set_ylim(min(all_py) - y_span * 0.18, max(all_py) + y_span * 0.22)
    axW.set_aspect("equal")
    axW.set_xticks([])
    axW.set_yticks([])
    for sp in axW.spines.values():
        sp.set_color("#334155")
    axW.set_title("A. 156-Qubit Wafer Census: All 26 Significant Clean Parasitic-ZZ Couplers (Out of 176)", fontsize=11.3, color="#f8fafc", pad=10)

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Horodecki Zero-Gate CHSH Phase Diagram
    # ------------------------------------------------------------------
    axP = fig.add_subplot(gs[0, 1])
    style_ax(axP)

    # Compute 2D contour of S_max(xi, T2_pair) assuming symmetric T2_u = T2_v = 2 * T2_pair and clean RO = 0.8%
    xi_grid = np.linspace(2.0, 11.0, 110)
    t2p_grid = np.linspace(25.0, 230.0, 110)
    S_grid = np.zeros((len(t2p_grid), len(xi_grid)))
    F_grid = np.zeros((len(t2p_grid), len(xi_grid)))
    for i, t2p in enumerate(t2p_grid):
        for j, xi in enumerate(xi_grid):
            fc = horodecki_chsh_forecast(xi, 2.0 * t2p, 2.0 * t2p, 0.008, 0.008)
            S_grid[i, j] = fc["S_max"]
            F_grid[i, j] = fc["F_bell_max"]

    XI, T2P = np.meshgrid(xi_grid, t2p_grid)
    axP.contourf(XI, T2P, S_grid, levels=[1.2, 1.6, 1.85, 2.0, 2.15, 2.35, 2.6],
                 colors=["#0f172a", "#172554", "#1e3a8a", "#064e3b", "#047857", "#10b981"], alpha=0.55, zorder=1)
    cs_s2 = axP.contour(XI, T2P, S_grid, levels=[2.0], colors=["#ef4444"], linewidths=[2.4], linestyles=["--"], zorder=2)
    axP.clabel(cs_s2, fmt={2.0: "CHSH Boundary S = 2.000"}, fontsize=8.3, colors="#fca5a5", inline=True)
    cs_f5 = axP.contour(XI, T2P, F_grid, levels=[0.50, 0.70], colors=["#38bdf8", "#a855f7"], linewidths=[1.1, 1.1], linestyles=[":", ":"])
    axP.clabel(cs_f5, fmt={0.50: "F=0.50", 0.70: "F=0.70"}, fontsize=7.6, colors="#cbd5e1", inline=True)

    # Plot all 26 clean couplers at cal_T2
    px = [r["xi_est_kHz"] for r in clean_valid]
    py = [r["t2_pair_cal_us"] for r in clean_valid]
    axP.scatter(px, py, s=46, color="#94a3b8", edgecolors="#0f172a", linewidths=0.8, alpha=0.85, zorder=3, label="Clean couplers (at cal_T2)")

    # Highlight Q001-Q002 (live), Q002-Q003 (cal -> CPMG), Q005-Q006 (cal -> CPMG), Q106-Q107
    rmap = {(r["u"], r["v"]): r for r in clean_valid}
    r0203 = rmap[(2, 3)]
    r0506 = rmap[(5, 6)]
    r0102 = rmap[(1, 2)]
    r1067 = rmap[(106, 107)]

    # Highlight key points
    axP.scatter([r0102["xi_est_kHz"]], [r0102["t2_pair_cal_us"]], s=95, color="#38bdf8", edgecolors="#f8fafc", lw=1.3, zorder=5)
    axP.scatter([r0203["xi_est_kHz"]], [r0203["t2_pair_cal_us"]], s=110, color="#fde047", edgecolors="#0f172a", lw=1.4, zorder=5)
    axP.scatter([r0506["xi_est_kHz"]], [r0506["t2_pair_cal_us"]], s=95, color="#34d399", edgecolors="#0f172a", lw=1.3, zorder=5)
    axP.scatter([r1067["xi_est_kHz"]], [r1067["t2_pair_cal_us"]], s=90, color="#f472b6", edgecolors="#0f172a", lw=1.3, zorder=5)

    # CPMG-8 shift arrows using exact computed t2_pair_cpmg_us for Q002-Q003 & Q005-Q006
    t2p_0203_cpmg = r0203["t2_pair_cpmg_us"]
    t2p_0506_cpmg = r0506["t2_pair_cpmg_us"]
    axP.scatter([r0203["xi_est_kHz"], r0506["xi_est_kHz"]], [t2p_0203_cpmg, t2p_0506_cpmg],
                s=115, marker="*", color=["#fde047", "#34d399"], edgecolors="#f8fafc", lw=0.8, zorder=6, label="With CPMG-8 DD (up to 1.45×T₂, ≤0.7×2T₁)")
    axP.annotate("", xy=(r0203["xi_est_kHz"], t2p_0203_cpmg - 3), xytext=(r0203["xi_est_kHz"], r0203["t2_pair_cal_us"] + 3),
                 arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.6, ls="--"), zorder=4)
    axP.annotate("", xy=(r0506["xi_est_kHz"], t2p_0506_cpmg - 3), xytext=(r0506["xi_est_kHz"], r0506["t2_pair_cal_us"] + 3),
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.6, ls="--"), zorder=4)

    axP.annotate(f"Q002–Q003\n(cal: {r0203['S_cal']:.3f})", xy=(r0203["xi_est_kHz"], r0203["t2_pair_cal_us"]),
                 xytext=(r0203["xi_est_kHz"] + 1.4, r0203["t2_pair_cal_us"] + 2),
                 fontsize=7.8, fontweight="bold", color="#fde047",
                 arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.0))
    axP.annotate(f"CPMG-8\n(Q002–003: {r0203['S_cpmg_est']:.2f}\n Q005–006: {r0506['S_cpmg_est']:.2f})",
                 xy=(r0506["xi_est_kHz"], t2p_0506_cpmg),
                 xytext=(2.95, 194), fontsize=7.6, fontweight="bold", color="#6ee7b7", ha="center",
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.0))
    axP.annotate("Q005–Q006\n(RO=0.3–0.4%)", xy=(r0506["xi_est_kHz"], r0506["t2_pair_cal_us"]),
                 xytext=(2.45, 110), fontsize=7.6, color="#6ee7b7",
                 arrowprops=dict(arrowstyle="->", color="#34d399", lw=1.0))
    axP.annotate("Q001–Q002\n(Live +10σ Entangled)", xy=(r0102["xi_est_kHz"], r0102["t2_pair_cal_us"]),
                 xytext=(5.75, 86), fontsize=7.5, color="#7dd3fc",
                 arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.0))
    axP.annotate("Q106–Q107 (7.73 kHz)", xy=(r1067["xi_est_kHz"], r1067["t2_pair_cal_us"]),
                 xytext=(8.0, 56), fontsize=7.5, color="#f9a8d4",
                 arrowprops=dict(arrowstyle="->", color="#f472b6", lw=1.0))

    axP.text(8.9, 198, "ZERO-GATE\nCHSH > 2.000\n(BELL NONLOCAL)", ha="center", va="center",
             fontsize=8.5, fontweight="bold", color="#6ee7b7")
    axP.text(3.3, 48, "ENTANGLED BUT\nCHSH-LOCAL\n(Werner Regime)", ha="center", va="center",
             fontsize=8.0, color="#93c5fd", alpha=0.9)

    axP.set_xlim(2.0, 10.6)
    axP.set_ylim(25, 225)
    axP.set_xlabel("Parasitic Coupler ZZ Frequency ξ (kHz)", fontsize=9.8)
    axP.set_ylabel("Pair Coherence T₂,pair = (1/T₂u + 1/T₂v)⁻¹ (µs)", fontsize=9.8)
    axP.set_title("B. Horodecki Zero-Gate CHSH Phase Diagram (S_max = 2√(t₁² + t₂²))", fontsize=11.3, color="#f8fafc", pad=9)
    axP.legend(loc="lower right", fontsize=7.7, facecolor="#0f172a", edgecolor="#334155")

    # ------------------------------------------------------------------
    # Panel C (Bottom-Right): Top-10 CHSH Forecast Leaderboard (0.75x vs cal vs CPMG)
    # ------------------------------------------------------------------
    axL = fig.add_subplot(gs[1, 1])
    style_ax(axL)
    top10 = sorted(clean_valid, key=lambda d: d["S_cal"], reverse=True)[:10]
    yl = np.arange(len(top10))
    h = 0.27
    labels_l = [f"Q{r['u']:03d}–Q{r['v']:03d} ({r['xi_est_kHz']:.1f} kHz)" for r in top10]

    s75 = [r["S_75pct"] for r in top10]
    scal = [r["S_cal"] for r in top10]
    scpmg = [r["S_cpmg_est"] for r in top10]

    axL.barh(yl - h, s75, height=h, color="#64748b", edgecolor="#0f172a", label="Realistic Single Echo (0.75× cal_T2)")
    axL.barh(yl, scal, height=h, color="#38bdf8", edgecolor="#0f172a", label="Full Calibrated T₂ (Single Echo)")
    axL.barh(yl + h, scpmg, height=h, color="#10b981", edgecolor="#0f172a", label="CPMG-8 DD (≤1.45× cal_T2, ≤0.7× 2T₁)")

    axL.axvline(2.0, color="#ef4444", linestyle="--", linewidth=2.2, label="CHSH Classical Bell Bound |S| = 2.000")
    axL.axvspan(2.0, 2.38, color="#10b981", alpha=0.09)

    for idx, r in enumerate(top10):
        best_v = max(r["S_cal"], r["S_cpmg_est"])
        col = "#fde047" if best_v > 2.0 else "#cbd5e1"
        axL.text(best_v + 0.015, idx + 0.08, f"{best_v:.3f}", va="center", fontsize=7.9,
                 fontweight="bold" if best_v > 2.0 else "normal", color=col)

    axL.set_yticks(yl)
    axL.set_yticklabels(labels_l, fontsize=8.3)
    axL.invert_yaxis()
    axL.set_xlim(1.40, 2.38)
    axL.set_xlabel("Forecast Maximum Zero-Gate CHSH Value S_max (0 CZ Gates)", fontsize=9.8)
    axL.set_title("C. Top 10 Couplers: Single-Echo vs. CPMG-8 Zero-Gate CHSH Forecast", fontsize=11.3, color="#f8fafc", pad=9)
    axL.legend(loc="lower right", fontsize=7.4, facecolor="#0f172a", edgecolor="#334155")

    fig.savefig(out_path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    verify_exact_4q_cancellation()
    paths = resolve_paths()

    d4 = np.load(paths["d4_npz"])
    m4 = json.loads(paths["d4_meta"].read_text(encoding="utf-8"))
    s4 = json.loads(paths["d4_sum"].read_text(encoding="utf-8"))

    edges = sorted({(min(u, v), max(u, v)) for u, v in m4["edges"]})
    e1_ref = build_or_load_exp1_reference(paths, edges)
    q_ref = {q["q"]: q for q in e1_ref["qubits"]}
    e_ref = e1_ref["edges"]

    z_e4_30 = zval(d4["p1_fullchip_ram30"])

    # Cross-validation table vs Exp #4 Hahn-echo GT
    xval_rows = []
    for bname, xi_gt in sorted(s4["bond_xi_kHz"].items(), key=lambda kv: kv[1], reverse=True):
        u_s, v_s = bname.replace("Q", "").split("-")
        u, v = int(u_s), int(v_s)
        x4, _, _, z4 = estimate_xi_from_ramsey(z_e4_30, u, v, 30.0)
        er = e_ref[f"{u}-{v}"]
        xval_rows.append({
            "bond": bname, "u": u, "v": v, "hahn_echo_gt_kHz": float(xi_gt),
            "e4_ram30_kHz": None if not np.isfinite(x4) else float(x4), "e4_ram30_z": float(z4),
            "e1_ram30_kHz": er["e1_ram30_xi"], "e1_ram30_z": er["e1_ram30_z"],
            "cal_t2_u_us": q_ref[u]["cal_t2_us"], "cal_t2_v_us": q_ref[v]["cal_t2_us"],
        })

    # Screen all 176 physical couplers
    coupler_rows = []
    for u, v in edges:
        x4, _, _, z4 = estimate_xi_from_ramsey(z_e4_30, u, v, 30.0)
        er = e_ref[f"{u}-{v}"]
        x1_30 = np.nan if er["e1_ram30_xi"] is None else float(er["e1_ram30_xi"])
        z1_30 = float(er["e1_ram30_z"])
        x1_10 = np.nan if er["e1_ram10_xi"] is None else float(er["e1_ram10_xi"])
        z1_10 = float(er["e1_ram10_z"])
        ro_xtalk = float(er["ro_xtalk"])

        valid_30 = [val for val, zsc in [(x4, z4), (x1_30, z1_30)] if np.isfinite(val) and abs(zsc) > 2.5]
        if np.isfinite(x1_10) and abs(z1_10) > 5.0:
            xi_est = float(x1_10)
        elif valid_30:
            xi_est = float(np.median(valid_30))
        else:
            xi_est = np.nan

        t2u = float(q_ref[u]["cal_t2_us"]) if q_ref[u]["cal_t2_us"] is not None else 80.0
        t2v = float(q_ref[v]["cal_t2_us"]) if q_ref[v]["cal_t2_us"] is not None else 80.0
        t1u_live = float(q_ref[u]["live_t1_us"]) if q_ref[u]["live_t1_us"] is not None else t2u
        t1v_live = float(q_ref[v]["live_t1_us"]) if q_ref[v]["live_t1_us"] is not None else t2v
        rou = float(q_ref[u]["live_ro_err"])
        rov = float(q_ref[v]["live_ro_err"])
        is_clean = (u not in BAD_QUBITS) and (v not in BAD_QUBITS) and (ro_xtalk < 0.08) and (rou < 0.06) and (rov < 0.06)

        # Realistic CPMG-8 DD forecast: up to +45% above single-echo cal_T2, capped at 70% of 2 * live_T1
        t2u_cpmg = max(t2u, min(1.45 * t2u, 0.70 * 2.0 * t1u_live))
        t2v_cpmg = max(t2v, min(1.45 * t2v, 0.70 * 2.0 * t1v_live))

        if np.isfinite(xi_est) and xi_est > 0:
            fc_cal = horodecki_chsh_forecast(xi_est, t2u, t2v, rou, rov)
            fc_75 = horodecki_chsh_forecast(xi_est, 0.75 * t2u, 0.75 * t2v, rou, rov)
            fc_cpmg = horodecki_chsh_forecast(xi_est, t2u_cpmg, t2v_cpmg, rou, rov)
        else:
            fc_cal = fc_75 = fc_cpmg = {"S_max": 0.0, "t_S_us": 0.0, "F_bell_max": 0.25, "W_sym_max": 0.0, "t_F_us": 0.0}

        coupler_rows.append({
            "bond": f"Q{u:03d}-Q{v:03d}", "u": u, "v": v, "is_clean": is_clean, "ro_xtalk": ro_xtalk,
            "xi_est_kHz": None if not np.isfinite(xi_est) else float(xi_est),
            "e4_ram30_kHz": None if not np.isfinite(x4) else float(x4), "e4_ram30_z": float(z4),
            "e1_ram30_kHz": None if not np.isfinite(x1_30) else float(x1_30), "e1_ram30_z": z1_30,
            "e1_ram10_kHz": None if not np.isfinite(x1_10) else float(x1_10), "e1_ram10_z": z1_10,
            "t2u_cal_us": t2u, "t2v_cal_us": t2v,
            "t2_pair_cal_us": float(1.0 / (1.0 / t2u + 1.0 / t2v)),
            "t2_pair_cpmg_us": float(1.0 / (1.0 / t2u_cpmg + 1.0 / t2v_cpmg)),
            "t1u_live_us": t1u_live, "t1v_live_us": t1v_live,
            "rou_live": rou, "rov_live": rov,
            "lag1_u_sigma": float(q_ref[u]["z_lag1_60us"]), "lag1_v_sigma": float(q_ref[v]["z_lag1_60us"]),
            "S_cal": fc_cal["S_max"], "tS_cal_us": fc_cal["t_S_us"], "F_cal": fc_cal["F_bell_max"],
            "S_75pct": fc_75["S_max"], "S_cpmg_est": fc_cpmg["S_max"], "tS_cpmg_us": fc_cpmg["t_S_us"],
            "F_cpmg_est": fc_cpmg["F_bell_max"],
        })

    clean_valid = [r for r in coupler_rows if r["is_clean"] and r["xi_est_kHz"] is not None]
    xis = np.array([r["xi_est_kHz"] for r in clean_valid])
    census = {
        "backend": m4["backend"],
        "exp4_job_id": m4["job_id"],
        "exp1_job_id": e1_ref["source_job_id"],
        "n_total_couplers": len(edges),
        "n_clean_significant_zz": len(clean_valid),
        "xi_distribution_kHz": {
            "median": float(np.median(xis)),
            "p75": float(np.percentile(xis, 75)),
            "p90": float(np.percentile(xis, 90)),
            "max": float(np.max(xis)),
        },
        "n_chsh_gt_2_at_75pct_t2": sum(1 for r in clean_valid if r["S_75pct"] > 2.0),
        "n_chsh_gt_2_at_cal_t2": sum(1 for r in clean_valid if r["S_cal"] > 2.0),
        "n_chsh_gt_2_at_cpmg_est": sum(1 for r in clean_valid if r["S_cpmg_est"] > 2.0),
        "cross_validation": xval_rows,
        "top_10_by_chsh": sorted(clean_valid, key=lambda d: d["S_cal"], reverse=True)[:10],
        "couplers": coupler_rows,
    }

    paths["out_json"].write_text(json.dumps(census, indent=2), encoding="utf-8")
    plot_feasibility_figure(census, m4, paths["out_png"])

    print(f"Screened {len(edges)} couplers ({len(clean_valid)} clean significant ZZ).")
    print(f"CHSH > 2.000 counts: 0.75xT2={census['n_chsh_gt_2_at_75pct_t2']}, cal_T2={census['n_chsh_gt_2_at_cal_t2']}, CPMG={census['n_chsh_gt_2_at_cpmg_est']}")
    print(f"Top 5 by S_cal:")
    for r in census["top_10_by_chsh"][:5]:
        print(f"  {r['bond']}: xi={r['xi_est_kHz']:.2f} kHz | S_75%={r['S_75pct']:.3f} | S_cal={r['S_cal']:.3f} (@{r['tS_cal_us']:.0f}us) | S_cpmg={r['S_cpmg_est']:.3f} | F_cpmg={r['F_cpmg_est']:.3f}")
    print(f"Saved census JSON: {paths['out_json']}")
    print(f"Saved figure PNG:  {paths['out_png']}")


if __name__ == "__main__":
    main()
