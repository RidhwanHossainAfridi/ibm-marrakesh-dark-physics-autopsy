"""0-Second Offline Check: Exact 2-Qubit Zero-Gate Bell-State Fidelity Witness.

Evaluates the complete 3-stabilizer Bell-state projector:
    Pi_s = (I + X_A X_B + s * Y_A Z_B + s * Z_A Y_B) / 4   (s = +/-1)
    W_sym = <X_A X_B> + s * (<Y_A Z_B> + <Z_A Y_B>)
    F_Bell = (1 + W_sym) / 4

For EVERY separable 2-qubit state (pure or mixed), W_sym <= 1.000 <=> F_Bell <= 0.500.
Works both in the workspace root and inside the standalone repository (data/ layout).
"""

import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
if (ROOT / "data" / "marrakesh_dark_physics_raw.npz").exists():
    NPZ_PATH = ROOT / "data" / "marrakesh_dark_physics_raw.npz"
    META_PATH = ROOT / "data" / "marrakesh_dark_physics_meta.json"
else:
    NPZ_PATH = ROOT / "marrakesh_dark_physics_raw.npz"
    META_PATH = ROOT / "marrakesh_dark_physics_meta.json"

data = np.load(NPZ_PATH)
meta = json.loads(META_PATH.read_text(encoding="utf-8"))
shots = int(meta["shots"])


def zval(bits: np.ndarray) -> np.ndarray:
    return 1.0 - 2.0 * bits.astype(np.float64)


# Independent exact matrix verification of Pi_s (rank-1 maximally entangled Bell projector)
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
for s in (+1.0, -1.0):
    Pi = 0.25 * (np.kron(I2, I2) + np.kron(X, X) + s * np.kron(Y, Z) + s * np.kron(Z, Y))
    evals = np.sort(np.linalg.eigvalsh(Pi))
    assert np.allclose(evals, [0, 0, 0, 1]), f"Pi_{s} is not rank-1 projector: {evals}"
    _, evecs = np.linalg.eigh(Pi)
    schmidt = np.linalg.svd(evecs[:, -1].reshape(2, 2), compute_uv=False)
    assert np.allclose(schmidt, [1 / np.sqrt(2), 1 / np.sqrt(2)]), f"Not maximally entangled: {schmidt}"

print("=== ZERO-GATE 2-QUBIT BELL-FIDELITY WITNESS (0 CZ GATES!) ===")
print("Verified: Pi_s = (I + XX + s*YZ + s*ZY)/4 is an exact rank-1 maximally-entangled Bell projector.")
print("Separable limit (all pure & mixed separable states): W_sym <= 1.000  <=>  F_Bell <= 0.500\n")

for t_us in [40, 80]:
    print(f"--- Hahn-Echoed Idle Delay t = {t_us} us ---")
    z_xxx = zval(data[f"p2_t{t_us}_XXX"])
    z_yzy = zval(data[f"p2_t{t_us}_YZY"])
    z_zyz = zval(data[f"p2_t{t_us}_ZYZ"])

    rows = []
    for t in meta["triads_p2"]:
        a, b, c = t["nodes"]
        # Bond (A, B): XX from XXX, Y_A Z_B from YZY, Z_A Y_B from ZYZ
        # Bond (B, C): XX from XXX, Y_B Z_C from ZYZ, Z_B Y_C from YZY
        bond_specs = [
            (f"{t['name']}[A-B]", a, b, z_xxx[:, a] * z_xxx[:, b], z_yzy[:, a] * z_yzy[:, b], z_zyz[:, a] * z_zyz[:, b]),
            (f"{t['name']}[B-C]", b, c, z_xxx[:, b] * z_xxx[:, c], z_zyz[:, b] * z_zyz[:, c], z_yzy[:, b] * z_yzy[:, c]),
        ]
        for label, u, v, xx, yz, zy in bond_specs:
            m_xx, e_xx = xx.mean(), xx.std(ddof=1) / np.sqrt(shots)
            m_yz, e_yz = yz.mean(), yz.std(ddof=1) / np.sqrt(shots)
            m_zy, e_zy = zy.mean(), zy.std(ddof=1) / np.sqrt(shots)
            s = 1.0 if (m_yz + m_zy) >= 0 else -1.0

            w = m_xx + s * (m_yz + m_zy)
            se_w = np.sqrt(e_xx**2 + e_yz**2 + e_zy**2)
            f_bell = 0.25 * (1.0 + w)
            se_f = 0.25 * se_w
            sigma = (w - 1.0) / se_w
            rows.append((sigma, label, u, v, m_xx, m_yz, m_zy, w, se_w, f_bell, se_f))

    rows.sort(reverse=True)
    for sigma, label, u, v, m_xx, m_yz, m_zy, w, se_w, f_bell, se_f in rows:
        tag = " *** ZERO-GATE ENTANGLED ***" if sigma > 3.0 else ""
        print(
            f"  {label:24s} (Q{u:03d}-Q{v:03d}) | XX={m_xx:+.3f} YZ={m_yz:+.3f} ZY={m_zy:+.3f} | "
            f"W_sym={w:.3f}+/-{se_w:.3f} | F_Bell={f_bell:.3f}+/-{se_f:.3f} ({sigma:+.1f}s){tag}"
        )
    print()
