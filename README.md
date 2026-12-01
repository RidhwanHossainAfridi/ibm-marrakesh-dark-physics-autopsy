# The Dark-Physics Autopsy (`ibm_marrakesh`, 156-Qubit Heron r2)

Live three-phase hardware forensics experiment on IBM Quantum's 156-qubit Heron r2 processor (`ibm_marrakesh`) designed to dissect three open physical mysteries uncovered across [**Experiment #1 (`ibm-marrakesh-156q-seismograph`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph), [**Experiment #2 (`ibm-marrakesh-false-vacuum-decay`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay), and [**Experiment #3 (`ibm-marrakesh-2d-quantum-butterfly`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-2d-quantum-butterfly):

1. **Phase 1 — Ghost-Bridge Relay Switch (`6 circuits`, `0 CZ` gates):** What physically carried the six FDR-confirmed non-adjacent `hop = 2` phase correlations (`Q005–Q007–Q009`, `Q087–Q107`, `Q110–Q112`, `Q131–Q151`) caught during Experiment #1's zero-gate `30 µs` Ramsey hold?
2. **Phase 2 — Zero-Gate Hahn-Echo Entanglement Witness (`8 circuits`, `0 CZ` gates):** Can idle parasitic `ZZ` crosstalk alone—with **zero two-qubit gates**—generate coherent quantum phase correlations or cross a formal separability bound $W > 1.000$?
3. **Phase 3 — $T_1$-Immune `|2⟩`-State Leakage Trap (`6 circuits`, `0 / 12 / 24` isolated `CZ`s):** Did transmon `|2⟩`-state leakage cause `Q111 (TV = 0.695)`, `Q029 (0.617)`, and `Q102 (0.553)` to overshoot the `0.50` depolarizing noise ceiling in Experiment #2?

All **20 circuits × 2,048 shots** (`40,960` shots; `6,389,760` individual qubit measurements) executed in a single **15-second** QPU job (`dc7fl62nj2vs73dodmj0`) with **0 SWAPs**, yielding three sharp, unscripted physical answers.

![4-Panel Dark-Physics Autopsy Master Dashboard](results/marrakesh_dark_physics_overview.png)

---

## Executive Summary (Job `dc7fl62nj2vs73dodmj0`)

| Metric | Live `ibm_marrakesh` Result |
| :--- | :--- |
| **Backend** | `ibm_marrakesh` (156-qubit Heron r2, Open Plan; `dt = 4 ns`, `align = 16 dt`) |
| **IBM Quantum Job ID** | `dc7fl62nj2vs73dodmj0` (`2026-12-01T16:49:51Z`) |
| **Batch Size & QPU Time** | 20 circuits × 2,048 shots (`6.39M` qubit measurements); **15 seconds** billed (`0.23706` RU) |
| **Transpilation Audit (`opt = 0`)** | **0 SWAPs**; exact **`0 CZ`s** across all 14 Phase 1–2 circuits; exact **`0 / 96 / 192 CZ`s** across Phase 3 |
| **Phase 1 — Ghost-Bridge Mechanism** | **Middle qubit `B` is the physical `ZZ` relay:** `Q007–Q008–Q009` turns **OFF** when `B` is pinned (`r = -0.007, -0.017`), switches **ON** at `B = \|+⟩_Z` (**`+0.079`, `+3.6σ`**), flips sign under `B` echo (**`-0.049`**), and shifts outer qubits by **`ΔP₁ = +0.395`** |
| **Phase 1/2 — Direct `hop = 2` NNN Check** | **Zero direct unwired `hop = 2` `ZZ`:** across all 8 triads at `80 µs` (`B` pinned in `\|0⟩`), `⟨Y_A Z_C⟩ = -0.011 .. +0.021` (all `\|z\| < 1σ`) |
| **Phase 2 — Zero-Gate Coherent `ZZ`** | Massive **`+13σ` to `+28.7σ`** connected Hahn-echo correlators with **0 CZ gates**, extracting **`ξ = 2.35–4.06 kHz`** of parasitic `ZZ` on active bonds (peak: `Q111–Q112` at **`4.06 kHz`**, `Q001–Q002` at **`3.75 kHz` / `+28.7σ`**) |
| **Phase 2 — Entanglement Witness** | 3-qubit `W₃` stayed below `1.0` (`max = 0.661 ± 0.029` on `Q110–111–112` due to $e^{-3t/T_2}$); 2-qubit bond **`Q001–Q002`** reached **`W₂ = 0.992 ± 0.027`** at `40 µs` — right at the `1.000` separability boundary with **0 CZs** |
| **Phase 3 — Isolated `\|2⟩` Leakage** | **Refuted for isolated single-bond `CZ`s:** all 16 tested qubits stayed within **`\|ΔS₂₄\| ≤ 0.024`** (`\|z\| ≤ 2.2σ`; `P₁@24 = 0.825–0.986`) |
| **Phase 3 — Real Smoking Gun (`0` CZs!)** | **`Q029` & `Q102` suffered a 100×–120× spontaneous hot/reset breakdown between Exp #1 and Exp #4** (`P₁(\|0⟩)` jumped `0.003 → 0.380/0.320/0.286` on `Q029` with `S@0 = 1.233`; `0.001 → 0.148/0.123/0.099` on `Q102` with `S@0 = 1.073`, plus collapsed $T_2$); `Q111` stayed cold in `\|0⟩` (`0.012`) with `ξ = 4.06 kHz` |

---

## 1. Spatial Forensics Map & The `Q029` / `Q102` Smoking Gun

![156-Qubit Autopsy Spatial Map and Q029/Q102 Idle Excitation Breakdown](results/marrakesh_dark_physics_wafer_and_decay.png)

### Why Specific Triads Formed "Ghost Bridges" in Experiment #1
Mapping the extracted zero-gate parasitic `ZZ` coupling $\xi$ directly onto `ibm_marrakesh`'s 156-qubit heavy-hex lattice reveals a clean topological rule:
- **Double-hot relays produce `hop = 2` ghost bridges:** Every Experiment #1 FDR-confirmed ghost bridge (`Q005–006–007–008–009`, `Q087–097–107`, `Q110–111–112`, `Q131–138–151`) sits on **two adjacent couplers simultaneously carrying `2.98–4.06 kHz` of parasitic `ZZ`**. When the middle qubit `B` is left in a superposition (`|+⟩`), its quantum/thermal Z-state simultaneously frequency-shifts both outer neighbors `A` and `C`, correlating their Ramsey outcomes despite zero direct `A ↔ C` wiring.
- **One-sided relays break the bridge:** Clean control `clean_ctrl_1` (`Q000–Q001–Q002`) has a completely cold `Q000–Q001` coupler (`ξ ≈ 0.0 kHz`, `conn⟨Y₀ Z₁⟩ = +0.004` at `80 µs`) right next to a blazing-hot `Q001–Q002` coupler (`ξ = 3.75 kHz`, `conn⟨Z₁ Y₂⟩ = +0.536`, **`+28.7σ`**!). Because `Q000` is decoupled from `Q001`, it never bridged to `Q002` in Experiment #1—and because `Q001` wasn't dephased by `Q000`, the `Q001–Q002` pair preserved high `⟨X₁ X₂⟩ = +0.620` at `40 µs`, pushing its zero-gate 2-qubit entanglement witness all the way to **`W₂ = 0.992 ± 0.027`**!

### Cracking the `Q029` / `Q102` vs. `Q111` Mystery from Experiment #2
Phase 3 was designed to test whether `24` repeated `CZ` gates on `|11⟩` pump `Q111`, `Q029`, or `Q102` into the leaked `|2⟩` transmon level. Surprisingly, isolated single-bond `24-CZ` driving caused almost zero sum-rule drift (`|ΔS₂₄| ≤ 0.024`, all `|z| ≤ 2.2σ`). Instead, the **`0-CZ` sum-rule baseline `S@0 = P_norm(1) + P_flip(1)`** and the **un-gated idle `|0⟩` circuits (`p1_iso_B0`, `p2_t80_NNN_*`)** caught the true culprit red-handed:
- **In Experiment #1 (earlier the same day):** `Q029` (`P₁(|0⟩) = 0.003`, `P₁(|1⟩) = 0.980`) and `Q102` (`P₁(|0⟩) = 0.001`, `P₁(|1⟩) = 0.922`) were pristine.
- **By Experiments #2–#4 (with ZERO `CZ` gates applied):** `Q029` jumped **~100×** to `P₁ = 0.380` at `0 µs` (`X·X`), relaxing monotonically to **`0.320`** at `30 µs` idle `|0⟩` and **`0.286`** at `80 µs` idle `|0⟩` (`S@0 = 1.233`), while `Q102` jumped **~120×** from `0.001` to **`0.148 → 0.123 → 0.099`** (`S@0 = 1.073`). Both also suffered catastrophic Hahn-echo dephasing (`⟨XXX⟩ = +0.052` and `+0.035` at `40 µs`). The downward relaxation slope with wait time proves genuine un-gated excited-state / failed-reset population rather than pure readout mislabeling or isolated `CZ` leakage.
- **`Q111` is a distinct physical mechanism:** Unlike `Q029` and `Q102`, `Q111` stayed cold in `|0⟩` (`0.012`), kept healthy Hahn-echo coherence (`⟨XXX⟩ = +0.295`), showed only mild `0`-CZ `|1⟩` loss (`S@0 = 0.944`, `ΔS₂₄ = -0.022 / -1.84σ` on `Q110–Q111`), and anchors the strongest parasitic `ZZ` bond among all ghost bridges (`Q111–Q112`: **`4.06 kHz`**, `+20.0σ`)—pointing to simultaneous multi-qubit brickwall driving or the stronger untested `Q111–Q112` bond during Experiment #2.

---

## 2. Physics & Mathematical Formulations

### 2.1 Zero-Gate Hahn-Echo `ZZ` Evolution & $T_2$-Invariant Frequency Extraction
On a 3-qubit chain `A — B — C` initialized in `|+++⟩`, applying a simultaneous midpoint Hahn echo (`X ⊗ X ⊗ X` at `t/2`) cancels all static single-qubit frequency detunings (`Z_i`) and slow classical phase jitter while leaving pairwise Ising interactions $H_{ZZ}/h = \frac{\xi_{AB}}{4} Z_A Z_B + \frac{\xi_{BC}}{4} Z_B Z_C$ strictly invariant (since $X_i X_j$ commutes with $Z_i Z_j$):

$$U_{\text{echo}}(t) = \exp\!\left(-i \frac{\pi \xi_{AB} t}{2} Z_A Z_B - i \frac{\pi \xi_{BC} t}{2} Z_B Z_C\right)$$

Under single-qubit dephasing ($V_i = e^{-t/T_{2,i}}$) and readout visibility $r_i$, the Hahn-echoed correlators on bond `A–B` satisfy:
$$\langle Y_A Z_B \rangle_{\text{conn}} = r_A r_B V_A \sin(\pi \xi_{AB} t), \quad \langle Z_A Y_B \rangle_{\text{conn}} = r_A r_B V_B \sin(\pi \xi_{AB} t)\cos(\pi \xi_{BC} t), \quad \langle X_A X_B \rangle = r_A r_B V_A V_B \cos(\pi \xi_{BC} t)$$

Taking the exact ratio cancels **both** qubit dephasing factors $V_A, V_B$ and the neighboring bond modulation $\cos(\pi \xi_{BC} t)$:

$$\sin(\pi \xi_{AB} t) = \sqrt{\frac{|\langle Y_A Z_B \rangle_{\text{conn}}\langle Z_A Y_B \rangle_{\text{conn}}|}{r_A r_B \, \langle X_A X_B \rangle}} \implies \xi_{AB} \approx \frac{1}{\pi t}\arcsin\!\sqrt{\frac{|\langle Y_A Z_B \rangle_{\text{conn}}\langle Z_A Y_B \rangle_{\text{conn}}|}{\langle X_A X_B \rangle}}$$

### 2.2 Formal Entanglement Witnesses ($W \le 1$ for All Separable States)
For any 2-qubit separable state $\rho_{AB} = \sum_k p_k \rho_A^{(k)} \otimes \rho_B^{(k)}$, Cauchy–Schwarz and the Bloch-sphere bound $\langle X \rangle^2 + \langle Y \rangle^2 + \langle Z \rangle^2 \le 1$ enforce:

$$W_{2q}(A, B) = |\langle X_A X_B \rangle| + |\langle Y_A Z_B \rangle| \le \sum_k p_k \sqrt{\langle X_A \rangle_k^2 + \langle Y_A \rangle_k^2}\sqrt{\langle X_B \rangle_k^2 + \langle Z_B \rangle_k^2} \le 1$$

The identical bound holds for $W_{2q}(B, C) = |\langle X_B X_C \rangle| + |\langle Z_B Y_C \rangle| \le 1$ and the 3-qubit bipartition witnesses $W_{A|BC} = |\langle X_A X_B X_C \rangle| + |\langle Y_A Z_B \rangle| \le 1$ and $W_{AB|C} = |\langle X_A X_B X_C \rangle| + |\langle Z_B Y_C \rangle| \le 1$. (Validated locally via `dark_physics_autopsy.py --validate`: pure classical correlated phase jitter gave `W = 0.583 ≤ 1.0`, whereas passive `ZZ` gave `W = 1.162 > 1.0`.)

### 2.3 $T_1$-Immune `|2⟩`-State Leakage Sum Rule
Preparing `|11⟩`, applying `(CZ)^{2k} = I` ($2k \in \{0, 12, 24\}$), and measuring both without (`norm`) and with (`flip`) a final calibrated `|0⟩ ↔ |1⟩` `X` pulse isolates non-computational `|2⟩` leakage:
- Ordinary $T_1$ decay (`|1⟩ → |0⟩`) swaps between `norm` and `flip`, leaving their sum $S(2k) = P_{\text{norm}}(1) + P_{\text{flip}}(1)$ **strictly invariant** (`≈ 1.000`).
- Population leaked into `|2⟩` is **untouched by the `|0⟩ ↔ |1⟩` `X` pulse**, so it classifies the same way in both circuits, driving $\Delta S_{24} = S(24) - S(0) \neq 0$ (positive if `|2⟩` reads as `1`, negative if `|2⟩` reads as `0`).

---

## 3. Complete Experimental Tables

### 3.1 Phase 1 — Ghost-Bridge Relay Switch (`30 µs` Ramsey, `0` CZ Gates)

| Triad | Nodes (`A-B-C`) | `r[B=0]` | `r[B=1]` | `r[B=+\|Z]` | `r[B=+\|X]` | `r[B_echo]` | `r[Full156]` | `ΔP₁(A)` (`B:0→1`) | `ΔP₁(C)` (`B:0→1`) | `r(A,B)` @ `B+\|Z` | `r(B,C)` @ `B+\|Z` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ghost_Q005_007` | `005-006-007` | `+0.051` | `+0.021` | `-0.035` | `-0.010` | `+0.054` | `-0.002` | `-0.088` | **`+0.395`** | `-0.094` | **`+0.270`** |
| `ghost_Q007_009` | `007-008-009` | `-0.007` | `-0.017` | **`+0.079`** | **`+0.054`** | **`-0.049`** | `+0.012` | **`+0.395`** | **`+0.154`** | **`+0.195`** | **`+0.198`** |
| `ghost_Q087_107` | `087-097-107` | `+0.039` | `-0.006` | **`+0.049`** | `+0.040` | `+0.001` | **`+0.048`** | `+0.072` | `+0.102` | `+0.061` | **`+0.219`** |
| `ghost_Q110_112` | `110-111-112` | `-0.025` | `-0.007` | **`-0.058`** | `-0.003` | `+0.037` | `-0.009` | **`-0.177`** | **`+0.167`** | **`-0.178`** | **`+0.243`** |
| `ghost_Q131_151` | `131-138-151` | `+0.002` | `-0.023` | `-0.019` | `-0.005` | `-0.007` | **`-0.048`** | **`-0.192`** | **`+0.207`** | **`-0.210`** | **`+0.160`** |
| `cz_defect_Q029` | `028-029-030` | `-0.026` | `+0.008` | `-0.018` | `-0.014` | `+0.014` | `+0.024` | `+0.042` | `+0.064` | `+0.003` | `+0.073` |
| `cz_defect_Q102` | `101-102-103` | `+0.001` | `+0.015` | `-0.017` | `+0.016` | `-0.008` | `+0.034` | `+0.024` | `+0.036` | `+0.000` | `-0.026` |
| `clean_ctrl_1` | `000-001-002` | `-0.037` | `+0.030` | `+0.001` | `-0.016` | `+0.015` | `-0.011` | `+0.026` | `+0.095` | `+0.041` | `+0.092` |
| `clean_ctrl_2` | `012-011-018` | `-0.022` | `-0.015` | `+0.003` | `+0.005` | `-0.036` | `-0.022` | **`-0.195`** | `+0.043` | **`-0.207`** | `+0.066` |

### 3.2 Phase 2 — Zero-Gate Hahn-Echoed `ZZ` Correlators, Witnesses & Parasitic `ξ` (`0` CZ Gates)

| Triad (`A-B-C`) | `⟨XXX⟩` (`40µs`) | `conn⟨Y_A Z_B⟩` (`40µs → 80µs`) | `conn⟨Z_B Y_C⟩` (`40µs → 80µs`) | Max `W₃` (`40µs`) | Best `W₂` (`40µs`, bond) | `ξ_AB` / `ξ_BC` | `80µs` NNN `⟨Y_A Z_C⟩` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ghost_Q007_009` (`007-008-009`) | `+0.301` | `+0.280 (+13.2σ) → +0.288 (+13.6σ)` | `+0.290 (+13.7σ) → +0.352 (+17.0σ)` | `0.591 ± 0.030` | `0.729 ± 0.029` (`Q008-009`) | `3.64 / 2.98 kHz` | `+0.000 ± 0.022` |
| `ghost_Q087_107` (`087-097-107`) | `+0.297` | `+0.300 (+14.2σ) → +0.327 (+15.6σ)` | `+0.306 (+14.5σ) → +0.381 (+18.7σ)` | `0.604 ± 0.030` | `0.704 ± 0.029` (`Q097-107`) | `3.35 / 3.56 kHz` | `-0.011 ± 0.022` |
| `ghost_Q110_112` (`110-111-112`) | `+0.295` | `+0.222 (+10.3σ) → +0.270 (+12.7σ)` | **`+0.367 (+17.8σ) → +0.405 (+20.0σ)`** | **`0.661 ± 0.029`** | `0.814 ± 0.029` (`Q111-112`) | `3.28 /` **`4.06 kHz`** | `+0.009 ± 0.022` |
| `ghost_Q131_151` (`131-138-151`) | `+0.260` | `+0.279 (+13.2σ) → +0.319 (+15.2σ)` | `+0.186 (+8.6σ) → +0.159 (+7.3σ)` | `0.541 ± 0.030` | `0.741 ± 0.029` (`Q131-138`) | `3.22 / 3.38 kHz` | `+0.021 ± 0.022` |
| `cz_defect_Q029` (`028-029-030`) | **`+0.052`** | `+0.180 (+8.3σ) → +0.134 (+6.1σ)` | `+0.075 (+3.4σ) → +0.043 (+1.9σ)` | `0.234 ± 0.031` | `0.210 ± 0.031` (`Q028-029`) | *(T₂ collapsed)* | `+0.010 ± 0.022` |
| `cz_defect_Q102` (`101-102-103`) | **`+0.035`** | `+0.043 (+1.9σ) → +0.069 (+3.1σ)` | `+0.131 (+6.0σ) → +0.103 (+4.7σ)` | `0.165 ± 0.031` | `0.255 ± 0.031` (`Q102-103`) | *(T₂ collapsed)* | `+0.016 ± 0.022` |
| `clean_ctrl_1` (`000-001-002`) | `+0.123` | `+0.018 (+0.8σ) → +0.004 (+0.2σ)` | **`+0.371 (+18.1σ) → +0.536 (+28.7σ)`** | `0.495 ± 0.030` | **`0.992 ± 0.027`** (`Q001-002`) | `~0.0 / 3.75 kHz` | `+0.001 ± 0.022` |
| `clean_ctrl_2` (`012-011-018`) | `+0.224` | `+0.264 (+12.4σ) → +0.281 (+13.2σ)` | `+0.138 (+6.3σ) → +0.142 (+6.5σ)` | `0.485 ± 0.030` | `0.614 ± 0.030` (`Q012-011`) | `3.43 / 2.35 kHz` | `+0.011 ± 0.022` |

### 3.3 Phase 3 — `|2⟩`-State Leakage Trap (`0 / 12 / 24` Isolated `CZ`s) & Exp #1 Baseline Shift

| Bond | Qubit | Exp #1 `P₁(\|0⟩)` | Exp #4 Idle `P₁(30µs)` | `P₁@0` (`X`) | `P₁@0` (`X·X`) | `S@0` | `P₁@24` | `S@24` | `ΔS₂₄ ± SE` (`z`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ghost_Q007_009` | `Q007` | `0.022` | *(outer)* | `0.976` | `0.020` | `0.996` | `0.947` | `0.994` | `-0.001 ± 0.008 (-0.2σ)` |
| `ghost_Q007_009` | `Q008` | `0.000` | `0.002` | `0.995` | `0.007` | `1.001` | `0.962` | `1.002` | `+0.000 ± 0.007 (+0.1σ)` |
| `ghost_Q087_107` | `Q087` | `0.002` | *(outer)* | `0.991` | `0.002` | `0.993` | `0.970` | `0.989` | `-0.004 ± 0.005 (-0.8σ)` |
| `ghost_Q087_107` | `Q097` | `0.004` | `0.002` | `0.989` | `0.003` | `0.992` | `0.975` | `0.995` | `+0.003 ± 0.005 (+0.6σ)` |
| `ghost_Q110_112` | `Q110` | `0.016` | *(outer)* | `0.992` | `0.015` | `1.006` | `0.986` | `1.012` | `+0.006 ± 0.006 (+1.1σ)` |
| `ghost_Q110_112` | **`Q111`** | `0.026` | `0.012` | **`0.916`** | `0.029` | **`0.944`** | `0.855` | `0.922` | `-0.022 ± 0.012 (-1.8σ)` |
| `ghost_Q131_151` | `Q131` | `0.008` | *(outer)* | `0.983` | `0.012` | `0.995` | `0.965` | `1.004` | `+0.009 ± 0.007 (+1.3σ)` |
| `ghost_Q131_151` | `Q138` | `0.076` | `0.026` | `0.960` | `0.033` | `0.993` | `0.939` | `0.974` | `-0.020 ± 0.009 (-2.2σ)` |
| `cz_defect_Q029` | `Q028` | `0.006` | *(outer)* | `0.979` | `0.015` | `0.994` | `0.896` | `0.984` | `-0.010 ± 0.010 (-1.0σ)` |
| `cz_defect_Q029` | **`Q029`** | **`0.003`** | **`0.320`** | **`0.853`** | **`0.380`** | **`1.233`** | `0.825` | `1.209` | `-0.024 ± 0.019 (-1.3σ)` |
| `cz_defect_Q102` | `Q101` | `0.021` | *(outer)* | `0.954` | `0.068` | `1.022` | `0.927` | `1.011` | `-0.011 ± 0.011 (-1.0σ)` |
| `cz_defect_Q102` | **`Q102`** | **`0.001`** | **`0.123`** | `0.924` | **`0.148`** | **`1.073`** | `0.887` | `1.062` | `-0.010 ± 0.015 (-0.7σ)` |
| `clean_ctrl_1` | `Q000` | `0.001` | *(outer)* | `0.981` | `0.007` | `0.988` | `0.869` | `0.986` | `-0.002 ± 0.011 (-0.2σ)` |
| `clean_ctrl_1` | `Q001` | `0.024` | `0.012` | `0.973` | `0.016` | `0.989` | `0.928` | `0.995` | `+0.006 ± 0.009 (+0.7σ)` |
| `clean_ctrl_2` | `Q012` | `0.011` | *(outer)* | `0.984` | `0.012` | `0.996` | `0.977` | `0.995` | `-0.001 ± 0.006 (-0.3σ)` |
| `clean_ctrl_2` | `Q011` | `0.003` | `0.034` | `0.964` | `0.051` | `1.015` | `0.914` | `1.032` | `+0.017 ± 0.011 (+1.5σ)` |

---

## 4. Three-Phase Circuit Schematics

![Three-Phase Dark-Physics Autopsy Circuit Schematics](results/circuits/dark_physics_autopsy_circuits.png)

---

## Repository Contents

- **Live 20-Circuit QPU Experiment & Local Witness Validator:** [dark_physics_autopsy.py](dark_physics_autopsy.py) (supports `--validate` for 0s QPU local witness math + 0-SWAP transpilation audit)
- **Standalone Offline Forensics Analyzer, Figure & Circuit Renderer:** [analyze_dark_physics.py](analyze_dark_physics.py)
- **IBM Credentials Loader:** [ibm_quantum.py](ibm_quantum.py)
- **Raw 156-Qubit Dataset (`20 × 2,048 × 156 = 6.39M` measurements):** [data/marrakesh_dark_physics_raw.npz](data/marrakesh_dark_physics_raw.npz)
- **Triads, Bonds, Transpilation Audit, Heavy-Hex Coordinates & Usage Metadata:** [data/marrakesh_dark_physics_meta.json](data/marrakesh_dark_physics_meta.json)
- **Machine-Readable Summary (JSON):** [results/marrakesh_dark_physics_summary.json](results/marrakesh_dark_physics_summary.json)
- **Detailed Technical Report:** [results/marrakesh_dark_physics_report.md](results/marrakesh_dark_physics_report.md)
- **Publication Figures & Circuit Artifacts:**
  - [results/marrakesh_dark_physics_overview.png](results/marrakesh_dark_physics_overview.png)
  - [results/marrakesh_dark_physics_wafer_and_decay.png](results/marrakesh_dark_physics_wafer_and_decay.png)
  - [results/circuits/dark_physics_autopsy_circuits.png](results/circuits/dark_physics_autopsy_circuits.png)
  - [results/circuits/dark_physics_autopsy_circuits.txt](results/circuits/dark_physics_autopsy_circuits.txt)
  - [results/circuits/dark_physics_phase2_witness_3q.qasm](results/circuits/dark_physics_phase2_witness_3q.qasm)

---

## Reproducing Offline (0s QPU Time, No IBM Account Needed)

All 6,389,760 live qubit measurements (`data/marrakesh_dark_physics_raw.npz`) and hardware metadata (`data/marrakesh_dark_physics_meta.json`) are included so you can reproduce every number, statistical test, figure, and circuit schematic locally:

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate
pip install -r requirements.txt

# Re-compute all Phase 1-3 statistics, parasitic ZZ frequencies, figures & circuit schematics
python analyze_dark_physics.py
```

## Running Fresh Live Data on `ibm_marrakesh`

1. Copy `.env.example` to `.env` and add your IBM Quantum Platform API key.
2. Run the local 3-qubit witness sanity check + 0-SWAP hardware transpilation audit (0s QPU time):
   ```bash
   python dark_physics_autopsy.py --validate
   ```
3. Execute all 20 circuits live on `ibm_marrakesh` (~15s QPU time):
   ```bash
   python dark_physics_autopsy.py
   ```

## Related Experiments in This Series

1. [ibm-quantum-chsh-bell-test](https://github.com/RidhwanHossainAfridi/ibm-quantum-chsh-bell-test) — Live CHSH Bell inequality violation (`|S| = 2.6333 ± 0.0235`, `26.93σ`)
2. [blind-brane-5d-interferometer](https://github.com/RidhwanHossainAfridi/blind-brane-5d-interferometer) — Synthetic 5D Golden-Ratio extra-dimensions interferometer (`r = 0.9982`, `-0.4493` / `21.9σ < 0`)
3. [ibm-marrakesh-156q-seismograph](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph) — 156-qubit hardware forensics & live TLS telegraphing map (Exp #1)
4. [ibm-marrakesh-false-vacuum-decay](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay) — 86-qubit False Vacuum Decay & quark-style confinement snake (Exp #2)
5. [ibm-marrakesh-2d-quantum-butterfly](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-2d-quantum-butterfly) — 73-qubit 2D Quantum Butterfly Effect & Lieb–Robinson causality audit (Exp #3)

## License

MIT — see [LICENSE](LICENSE).
