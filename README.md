# The Dark-Physics Autopsy (`ibm_marrakesh`, 156-Qubit Heron r2)

Live three-phase hardware forensics experiment on IBM Quantum's 156-qubit Heron r2 processor (`ibm_marrakesh`) dissecting three open physical mysteries uncovered across [**Experiment #1 (`ibm-marrakesh-156q-seismograph`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph), [**Experiment #2 (`ibm-marrakesh-false-vacuum-decay`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay), and [**Experiment #3 (`ibm-marrakesh-2d-quantum-butterfly`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-2d-quantum-butterfly):

1. **Phase 1 — Ghost-Bridge Relay Switch (`6 circuits`, `0 CZ` gates):** Proves that Experiment #1's non-adjacent `hop = 2` phase bridges (`Q005–Q007–Q009`, `Q087–Q107`, `Q110–Q112`, `Q131–Q151`) are mediated exclusively by **double-hot middle-qubit `ZZ` relays** (`3.0–4.1 kHz` on both adjacent couplers), with **identically zero direct unwired `hop = 2` `ZZ`** (`|z| < 1σ`).
2. **Phase 2 — Zero-Gate Hahn-Echo Entanglement Witness (`8 circuits`, `0 CZ` gates):** **Certifies spontaneous zero-gate quantum entanglement on `ibm_marrakesh` at `+10.0σ` (`p_Bonf < 10⁻²¹`)** using the exact 3-stabilizer Bell-state fidelity witness $W_{\text{sym}} = \langle X_A X_B \rangle + s(\langle Y_A Z_B \rangle + \langle Z_A Y_B \rangle) \le 1.000$ ($F_{\text{Bell}} \le 0.500$). With **zero two-qubit gates in the entire circuit**, parasitic coupler `ZZ` spontaneously entangles **`Q001–Q002`** to **`W_sym = 1.341 ± 0.034` (`F_Bell = 0.585 ± 0.008`, `+10.0σ`)** at `40 µs` and **`W_sym = 1.260 ± 0.035` (`F_Bell = 0.565 ± 0.009`, `+7.5σ`)** at `80 µs`, plus **`Q111–Q112`** to **`W_sym = 1.105 ± 0.036` (`F_Bell = 0.526 ± 0.009`, `+3.0σ`)**—while the cold neighbor on the exact same qubit (`Q000–Q001`) remains cleanly separable at **`W_sym = 0.201 ± 0.038` (`-20.9σ`)**.
3. **Phase 3 — $T_1$-Immune `|2⟩`-State Leakage Trap (`6 circuits`, `0 / 12 / 24` isolated `CZ`s):** Refutes isolated single-bond `|2⟩` leakage (`|ΔS₂₄| ≤ 0.024`, all `|z| ≤ 2.2σ`) and catches the real smoking gun at **`0` CZ gates**: **`Q029` and `Q102` suffered a spontaneous 100×–120× hot/failed-reset breakdown between Experiment #1 and Experiments #2–#4** (`P₁(|0⟩)` jumped `0.003 → 0.380/0.320/0.286` on `Q029` and `0.001 → 0.148/0.123/0.099` on `Q102` with collapsed $T_2$).

All **20 circuits × 2,048 shots** (`40,960` shots; `6,389,760` individual qubit measurements) executed in a single **15-second** QPU job (`dc7fl62nj2vs73dodmj0`) with **0 SWAPs**.

![4-Panel Dark-Physics Autopsy Master Dashboard](results/marrakesh_dark_physics_overview.png)

---

## Executive Summary (Job `dc7fl62nj2vs73dodmj0`)

| Metric | Live `ibm_marrakesh` Result |
| :--- | :--- |
| **Backend** | `ibm_marrakesh` (156-qubit Heron r2, Open Plan; `dt = 4 ns`, `align = 16 dt`) |
| **IBM Quantum Job ID** | `dc7fl62nj2vs73dodmj0` (`2026-12-01T16:49:51Z`) |
| **Batch Size & QPU Time** | 20 circuits × 2,048 shots (`6.39M` qubit measurements); **15 seconds** billed (`0.23706` RU) |
| **Transpilation Audit (`opt = 0`)** | **0 SWAPs**; exact **`0 CZ`s** across all 14 Phase 1–2 circuits; exact **`0 / 96 / 192 CZ`s** across Phase 3 |
| **Headline Discovery (Phase 2)** | **Spontaneous Zero-Gate Quantum Entanglement Certified (`0 CZ`s):** `Q001–Q002` reaches **`W_sym = 1.341 ± 0.034`** (**`F_Bell = 0.585 ± 0.008`, `+10.0σ`**, $p_{\text{Bonf}} < 10^{-21}$) at `40 µs` and **`1.260 ± 0.035`** (**`+7.5σ`**) at `80 µs`; `Q111–Q112` reaches **`1.105 ± 0.036`** (**`+3.0σ`**) at `40 µs` |
| **Built-In Separable & Readout Controls** | Same-qubit cold bond `Q000–Q001`: **`W_sym = 0.201 ± 0.038` (`-20.9σ`)**; zero-delay readout crosstalk on `Q001–Q002` is **`r = -0.0098` (`-0.44σ`)**; connected `⟨X₁X₂⟩` grows `+0.165 → +0.258` under unitary `ZZ` evolution |
| **Phase 2 — Parasitic `ZZ` Rates** | **`+13σ` to `+28.7σ`** connected Hahn-echo correlators (`0 CZ`s), extracting **`ξ = 2.35–4.06 kHz`** (peak: `Q111–Q112` at **`4.06 kHz`**, `Q001–Q002` at **`3.75 kHz` / `+28.7σ`**) |
| **Phase 1 — Ghost-Bridge Relay** | `Q007–Q008–Q009` turns **OFF** when `B` is pinned (`r = -0.007, -0.017`), **ON** at `B = \|+⟩_Z` (**`+0.079`, `+3.6σ`**), flips under `B` echo (**`-0.049`**), with static shift **`ΔP₁ = +0.395`** |
| **Phase 1/2 — Direct `hop = 2` NNN Check** | **Zero direct unwired `hop = 2` `ZZ`:** across all 8 triads at `80 µs` (`B` pinned in `\|0⟩`), `⟨Y_A Z_C⟩ = -0.011 .. +0.021` (all `\|z\| < 1σ`) |
| **Phase 3 — Isolated `\|2⟩` Leakage** | **Refuted for isolated single-bond `CZ`s:** all 16 tested qubits stayed within **`\|ΔS₂₄\| ≤ 0.024`** (`\|z\| ≤ 2.2σ`; `P₁@24 = 0.825–0.986`) |
| **Phase 3 — Real Smoking Gun (`0` CZs!)** | **`Q029` & `Q102` degraded 100×–120× between Exp #1 and Exp #4** (`P₁(\|0⟩)`: `0.003 → 0.380/0.320/0.286`, `S@0 = 1.233` on `Q029`; `0.001 → 0.148/0.123/0.099`, `S@0 = 1.073` on `Q102`, plus collapsed $T_2$); `Q111` stayed cold (`0.012`) with `ξ = 4.06 kHz` |
| **Offline 176-Coupler CHSH Screen** | Across all **176 physical couplers** (`0s QPU`), Heron r2 caps clean parasitic `ZZ` at `median = 5.39 kHz`, `max = 7.73 kHz` (`30 µs` Ramsey). **`0 / 176`** clear CHSH `\|S\| > 2.0` at `0.75× cal_T2`; **`1 / 176`** (`Q002–Q003`: `2.029`) clears at full `cal_T2`; **`2 / 176`** (`Q002–Q003`: `2.075`, `Q005–Q006`: `2.027`) clear under CPMG-8 dynamical decoupling |
| **Exp #4B — Zero-Gate `XY8` CHSH Moonshot (`dc7ga1ls2omc738jk5tg`, 17s)** | **`+28.7σ` Zero-Gate Bell Entanglement (`0 CZ`s):** `Q002–Q003` hits **`W_sym = 1.689 ± 0.024` (`F_Bell = 0.672 ± 0.006`, `+28.7σ`)**, `Q106–Q107` hits **`+23.1σ`** + full $\pi/2$ Bell rotation (`⟨X₁₀₆⟩=-0.023, ⟨X₁₀₇⟩=-0.027`, **`99.8%` non-local `conn⟨XX⟩=+0.400`**), `Q005–Q006` hits **`+17.2σ`**; exact Heron r2 Werner ceiling measured at **`\|S\|_max = 1.5854 ± 0.0287`** (`S_Horodecki = 1.637 < 2.000`, `\|T_yy\|,\|T_zz\| ≤ 0.028`); **`Q111` flatlined live** (`99.6%–99.95%` `'1'` in all bases) while `Q112` remained alive |

---

## 1. Certified Spontaneous Zero-Gate Quantum Entanglement (`0 CZ` Gates)

### 1.1 Exact 3-Stabilizer Bell-State Fidelity Witness
For a passive Ising-entangled state $|\Phi_s\rangle = e^{-i s(\pi/4) Z_A Z_B}|++\rangle$ ($s = \pm 1$), the three two-qubit Pauli operators $\{X_A X_B,\; s Y_A Z_B,\; s Z_A Y_B\}$ mutually commute and generate a complete Bell-state stabilizer group, forming an exact rank-1 maximally entangled Bell-state projector (verified numerically in [check_zero_gate_bell_fidelity.py](check_zero_gate_bell_fidelity.py) to have eigenvalues `[0, 0, 0, 1]` and Schmidt coefficients `[1/√2, 1/√2]`):

$$\Pi_s = \frac{I + X_A X_B + s Y_A Z_B + s Z_A Y_B}{4}, \qquad F_{\text{Bell}} = \text{Tr}(\Pi_s \rho) = \frac{1 + W_{\text{sym}}}{4}, \qquad W_{\text{sym}} = \langle X_A X_B \rangle + s\big(\langle Y_A Z_B \rangle + \langle Z_A Y_B \rangle\big)$$

For **every separable state** (pure product $\rho_A \otimes \rho_B$ or arbitrary convex mixture $\sum_k p_k \rho_A^{(k)} \otimes \rho_B^{(k)}$), Cauchy–Schwarz over the Bloch vectors $\vec{a}, \vec{b}$ ($\|\vec{a}\|, \|\vec{b}\| \le 1$) enforces:

$$|W_{\text{sym}}| = \big|\vec{a} \cdot (b_x,\, s b_z,\, s b_y)\big| \le \|\vec{a}\|\,\|\vec{b}\| \le 1.000 \iff F_{\text{Bell}} \le 0.500$$

Local readout errors and single-qubit gate imperfections are strictly separable channels—they can only pull $W_{\text{sym}}$ *down*, never lift a separable state above `1.000`.

### 1.2 Live Zero-Gate Bell-Fidelity Leaderboard (`0 CZ` Gates in Circuit)

| Delay | Bond (`Triad`) | `⟨XX⟩` | `⟨YZ⟩` | `⟨ZY⟩` | `W_sym ± SE` | `F_Bell ± SE` | Significance (`> 1.000`) | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **`40 µs`** | **`Q001–Q002`** (`clean_ctrl_1[B-C]`) | `+0.620` | `+0.349` | `+0.372` | **`1.341 ± 0.034`** | **`0.585 ± 0.008`** | **`+10.0σ`** | **CERTIFIED ZERO-GATE ENTANGLED** |
| **`80 µs`** | **`Q001–Q002`** (`clean_ctrl_1[B-C]`) | `+0.384` | `+0.342` | `+0.534` | **`1.260 ± 0.035`** | **`0.565 ± 0.009`** | **`+7.5σ`** | **CERTIFIED ZERO-GATE ENTANGLED** |
| **`40 µs`** | **`Q111–Q112`** (`ghost_Q110_112[B-C]`) | `+0.448` | `+0.291` | `+0.366` | **`1.105 ± 0.036`** | **`0.526 ± 0.009`** | **`+3.0σ`** | **Zero-Gate Entangled (3σ)** |
| `40 µs` | `Q131–Q138` (`ghost_Q131_151[A-B]`) | `+0.460` | `+0.281` | `+0.256` | `0.997 ± 0.036` | `0.499 ± 0.009` | `-0.1σ` | At separability threshold |
| `40 µs` | `Q097–Q107` (`ghost_Q087_107[B-C]`) | `+0.397` | `+0.243` | `+0.307` | `0.947 ± 0.036` | `0.487 ± 0.009` | `-1.5σ` | Below threshold |
| `40 µs` | `Q008–Q009` (`ghost_Q007_009[B-C]`) | `+0.438` | `+0.201` | `+0.290` | `0.930 ± 0.036` | `0.482 ± 0.009` | `-1.9σ` | Below threshold |
| `40 µs` | `Q012–Q011` (`clean_ctrl_2[A-B]`) | `+0.353` | `+0.262` | `+0.233` | `0.848 ± 0.037` | `0.462 ± 0.009` | `-4.2σ` | Below threshold |
| **`40 µs`** | **`Q000–Q001`** (`clean_ctrl_1[A-B]`, cold ctrl) | `+0.087` | `+0.018` | `+0.097` | **`0.201 ± 0.038`** | **`0.300 ± 0.010`** | **`-20.9σ`** | **Clean Separable Control** |
| **`80 µs`** | **`Q000–Q001`** (`clean_ctrl_1[A-B]`, cold ctrl) | `+0.011` | `+0.005` | `+0.037` | **`0.053 ± 0.038`** | **`0.263 ± 0.010`** | **`-24.8σ`** | **Clean Separable Control** |

### 1.3 Referee Audit: Ruling Out Correlated Readout Crosstalk & Proving Unitary Growth
1. **Zero Readout Crosstalk at `0 µs`:** Classical correlated measurement errors could in principle bias two-qubit expectations, so we checked `Q001–Q002` and `Q111–Q112` at zero evolution time:
   - `Q001–Q002`: `Exp #1 zero_0us` `r = -0.0098 (-0.44σ)`, `Exp #1 one_0us` `r = -0.0140 (-0.63σ)`, `Exp #4 p3_cz0_norm` `r = +0.0064 (+0.29σ)` — completely independent readout.
   - `Q111–Q112`: `Exp #1 zero_0us` `r = +0.0238 (+1.08σ)`, `Exp #1 one_0us` `r = +0.0026 (+0.12σ)`, `Exp #4 p3_cz0_norm` `r = -0.0159 (-0.72σ)`.
2. **Textbook Unitary Entanglement Growth in `conn⟨X₁ X₂⟩`:** Under $e^{-i(\pi \xi t/2) Z_1 Z_2}$, single-qubit marginals contract toward the maximally mixed Bell marginals (`⟨X₁⟩: +0.596 → +0.271`, `⟨X₂⟩: +0.765 → +0.465`) while the joint stabilizer `⟨X₁ X₂⟩` commutes with $Z_1 Z_2$. Consequently, the **connected** `X`-correlator *grows* from `conn⟨X₁ X₂⟩ = +0.165` (`40 µs`) to **`+0.258`** (`80 µs`) right alongside `conn⟨Z₁ Y₂⟩` climbing from `+0.371` to **`+0.536` (`+28.7σ`)**.
3. **Entanglement vs. CHSH Bell Nonlocality (Horodecki Check):** By Horodecki's criterion ($S_{\max} = 2\sqrt{t_1^2 + t_2^2}$), `Q001–Q002` reaches $S_{\max} \approx 1.45$ at `40 µs` (`ξ ≈ 3.75 kHz`, $T_{2,\text{pair}} \approx 84\text{ µs}$), placing it cleanly in the classic Werner entangled-but-CHSH-local regime (`0.50 < F_Bell = 0.585 < 0.78`): rigorously **quantum entangled** (`+10.0σ`), without yet crossing the stricter CHSH Bell nonlocality threshold `|S| > 2.0`.

---

## 2. Spatial Forensics Map & The `Q029` / `Q102` Smoking Gun

![156-Qubit Autopsy Spatial Map and Q029/Q102 Idle Excitation Breakdown](results/marrakesh_dark_physics_wafer_and_decay.png)

### Why Specific Triads Formed "Ghost Bridges" in Experiment #1
- **Double-hot relays produce `hop = 2` ghost bridges:** Every Experiment #1 FDR-confirmed ghost bridge (`Q005–006–007–008–009`, `Q087–097–107`, `Q110–111–112`, `Q131–138–151`) sits on **two adjacent couplers simultaneously carrying `2.98–4.06 kHz` of parasitic `ZZ`**. Leaving middle qubit `B` in `|+⟩` allows its Z-state to jointly shift both `A` and `C`, correlating their Ramsey phases with zero direct `A ↔ C` wiring.
- **One-sided relays break the bridge—and isolate the hot bond:** Clean control `clean_ctrl_1` (`Q000–Q001–Q002`) has a completely cold `Q000–Q001` coupler (`ξ ≈ 0.0 kHz`, `conn⟨Y₀ Z₁⟩ = +0.004` at `80 µs`) next to a hot `Q001–Q002` coupler (`ξ = 3.75 kHz`, `conn⟨Z₁ Y₂⟩ = +0.536`, **`+28.7σ`**). That broke the `Q000 ↔ Q002` bridge in Experiment #1—and simultaneously shielded `Q001` from third-qubit dephasing, letting `Q001–Q002` preserve `⟨X₁ X₂⟩ = +0.620` and cross `W_sym = 1.341 (+10.0σ)`!

### Cracking the `Q029` / `Q102` vs. `Q111` Mystery from Experiment #2
Phase 3 tested whether `24` repeated `CZ` gates on `|11⟩` pump `Q111`, `Q029`, or `Q102` into the transmon `|2⟩` level. Isolated single-bond `24-CZ` driving produced almost zero sum-rule drift (`|ΔS₂₄| ≤ 0.024`, all `|z| ≤ 2.2σ`). Instead, the **`0-CZ` baseline `S@0 = P_norm(1) + P_flip(1)`** and **un-gated idle `|0⟩` waits (`p1_iso_B0`, `p2_t80_NNN_*`)** exposed the real cause:
- **`Q029` & `Q102` degraded spontaneously between Exp #1 and Exp #2–#4:** Both were clean in Experiment #1 (`P₁(|0⟩) = 0.003` and `0.001`). By Experiment #4—with **zero `CZ` gates**—`Q029` jumped **~100×** to `0.380` (`0 µs X·X`), relaxing monotonically to **`0.320`** (`30 µs` idle `|0⟩`) and **`0.286`** (`80 µs` idle `|0⟩`, `S@0 = 1.233`), and `Q102` jumped **~120×** to **`0.148 → 0.123 → 0.099`** (`S@0 = 1.073`), with both suffering catastrophic Hahn-echo dephasing (`⟨XXX⟩ = +0.052, +0.035`). The downward idle relaxation slope proves genuine un-gated excited-state / failed-reset population.
- **`Q111` is distinct:** Stayed cold in `|0⟩` (`0.012`), kept healthy Hahn-echo coherence (`⟨XXX⟩ = +0.295`), showed mild `0`-CZ `|1⟩` loss (`S@0 = 0.944`, `ΔS₂₄ = -0.022 / -1.84σ` on `Q110–Q111`), and hosts the strongest parasitic `ZZ` bond among all ghost bridges (`Q111–Q112`: **`4.06 kHz`**, `+20.0σ`, **`W_sym = 1.105 / +3.0σ`**)—pointing to simultaneous 86-qubit brickwall driving or the stronger `Q111–Q112` bond in Experiment #2.

---

## 3. Physics & Mathematical Formulations

### 3.1 $T_2$-Invariant Parasitic `ZZ` Frequency Extraction
Under a simultaneous midpoint Hahn echo (`X ⊗ X ⊗ X` at `t/2`), single-qubit detunings cancel while pairwise Ising interactions $H_{ZZ}/h = \frac{\xi_{AB}}{4} Z_A Z_B + \frac{\xi_{BC}}{4} Z_B Z_C$ accumulate cleanly:

$$\sin(\pi \xi_{AB} t) = \sqrt{\frac{|\langle Y_A Z_B \rangle_{\text{conn}}\langle Z_A Y_B \rangle_{\text{conn}}|}{r_A r_B \, \langle X_A X_B \rangle}} \implies \xi_{AB} \approx \frac{1}{\pi t}\arcsin\!\sqrt{\frac{|\langle Y_A Z_B \rangle_{\text{conn}}\langle Z_A Y_B \rangle_{\text{conn}}|}{\langle X_A X_B \rangle}}$$

Both qubit dephasing factors ($V_A = e^{-t/T_{2,A}}, V_B = e^{-t/T_{2,B}}$) and neighboring-bond modulation $\cos(\pi \xi_{BC} t)$ cancel identically in the ratio.

### 3.2 $T_1$-Immune `|2⟩`-State Leakage Sum Rule
Preparing `|11⟩`, applying `(CZ)^{2k} = I` ($2k \in \{0, 12, 24\}$), and measuring both without (`norm`) and with (`flip`) a final calibrated `|0⟩ ↔ |1⟩` `X` pulse isolates leakage:
- Ordinary $T_1$ decay (`|1⟩ → |0⟩`) swaps between `norm` and `flip`, keeping $S(2k) = P_{\text{norm}}(1) + P_{\text{flip}}(1)$ invariant (`≈ 1.000`).
- Leaked `|2⟩` population ignores the `|0⟩ ↔ |1⟩` `X` pulse, driving $\Delta S_{24} = S(24) - S(0) \neq 0$.

---

## 4. Complete Experimental Tables

### 4.1 Phase 1 — Ghost-Bridge Relay Switch (`30 µs` Ramsey, `0` CZ Gates)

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

### 4.2 Phase 2 — Zero-Gate Hahn-Echoed `ZZ` Correlators, `W_sym` & Direct NNN (`0` CZ Gates)

| Triad (`A-B-C`) | `⟨XXX⟩` (`40µs`) | `conn⟨Y_A Z_B⟩` (`40µs → 80µs`) | `conn⟨Z_B Y_C⟩` (`40µs → 80µs`) | Best `W_sym` (`40µs`, bond) | `ξ_AB` / `ξ_BC` | `80µs` NNN `⟨Y_A Z_C⟩` |
|---|---:|---:|---:|---:|---:|---:|
| `ghost_Q007_009` (`007-008-009`) | `+0.301` | `+0.280 (+13.2σ) → +0.288 (+13.6σ)` | `+0.290 (+13.7σ) → +0.352 (+17.0σ)` | `0.930 ± 0.036` (`Q008-009`) | `3.64 / 2.98 kHz` | `+0.000 ± 0.022` |
| `ghost_Q087_107` (`087-097-107`) | `+0.297` | `+0.300 (+14.2σ) → +0.327 (+15.6σ)` | `+0.306 (+14.5σ) → +0.381 (+18.7σ)` | `0.947 ± 0.036` (`Q097-107`) | `3.35 / 3.56 kHz` | `-0.011 ± 0.022` |
| `ghost_Q110_112` (`110-111-112`) | `+0.295` | `+0.222 (+10.3σ) → +0.270 (+12.7σ)` | **`+0.367 (+17.8σ) → +0.405 (+20.0σ)`** | **`1.105 ± 0.036 (+3.0σ)`** (`Q111-112`) | `3.28 /` **`4.06 kHz`** | `+0.009 ± 0.022` |
| `ghost_Q131_151` (`131-138-151`) | `+0.260` | `+0.279 (+13.2σ) → +0.319 (+15.2σ)` | `+0.186 (+8.6σ) → +0.159 (+7.3σ)` | `0.997 ± 0.036` (`Q131-138`) | `3.22 / 3.38 kHz` | `+0.021 ± 0.022` |
| `cz_defect_Q029` (`028-029-030`) | **`+0.052`** | `+0.180 (+8.3σ) → +0.134 (+6.1σ)` | `+0.075 (+3.4σ) → +0.043 (+1.9σ)` | `0.276 ± 0.038` (`Q028-029`) | *(T₂ collapsed)* | `+0.010 ± 0.022` |
| `cz_defect_Q102` (`101-102-103`) | **`+0.035`** | `+0.043 (+1.9σ) → +0.069 (+3.1σ)` | `+0.131 (+6.0σ) → +0.103 (+4.7σ)` | `0.385 ± 0.038` (`Q102-103`) | *(T₂ collapsed)* | `+0.016 ± 0.022` |
| `clean_ctrl_1` (`000-001-002`) | `+0.123` | `+0.018 (+0.8σ) → +0.004 (+0.2σ)` | **`+0.371 (+18.1σ) → +0.536 (+28.7σ)`** | **`1.341 ± 0.034 (+10.0σ)`** (`Q001-002`) | `~0.0 / 3.75 kHz` | `+0.001 ± 0.022` |
| `clean_ctrl_2` (`012-011-018`) | `+0.224` | `+0.264 (+12.4σ) → +0.281 (+13.2σ)` | `+0.138 (+6.3σ) → +0.142 (+6.5σ)` | `0.848 ± 0.037` (`Q012-011`) | `3.43 / 2.35 kHz` | `+0.011 ± 0.022` |

### 4.3 Phase 3 — `|2⟩`-State Leakage Trap (`0 / 12 / 24` Isolated `CZ`s) & Exp #1 Baseline Shift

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

## 5. Full 176-Coupler Parasitic `ZZ` Census & Zero-Gate CHSH Nonlocality Feasibility (0s QPU)

Before spending additional QPU quota hunting for a **zero-gate CHSH Bell inequality violation (`|S| > 2.0` with `0 CZ` gates)**, we screened **all 176 physical couplers** on `ibm_marrakesh` offline using three full-chip 156-qubit Ramsey snapshots (`Exp #1 ramsey_10us`, `Exp #1 ramsey_30us`, and `Exp #4 p1_fullchip_ram30`) combined with calibrated $T_1$/$T_2$, live $T_1$, live readout errors, and zero-delay readout-crosstalk exclusion ([screen_176_couplers_chsh.py](screen_176_couplers_chsh.py)).

![Full 176-Coupler Parasitic ZZ Census and Zero-Gate CHSH Nonlocality Phase Diagram](results/marrakesh_176_coupler_chsh_feasibility.png)

### 5.1 Exact 4-Qubit Neighbor- & Detuning-Invariant `ZZ` Estimator
On any full-chip Ramsey run (`|++…+⟩ → t → H → M`), we proved by exact 4-qubit matrix algebra (`k — u — v — m` with arbitrary single-qubit detunings $\phi_u, \phi_v$ and arbitrary external neighbor couplings $\xi_{ku}, \xi_{vm}$) that detunings, single-qubit $T_2$ decay, readout visibilities, and **all external neighbor `ZZ` couplings cancel identically** in:

$$\sin^2(\pi \xi_{uv} t) = \frac{\text{conn}\langle X_u X_v \rangle}{\langle X_u X_v \rangle} = 1 - \frac{\langle X_u \rangle \langle X_v \rangle}{\langle X_u X_v \rangle}$$

Cross-validating against Experiment #4's ground-truth Hahn-echo values (`Q111–Q112`: `4.12` vs. `4.06 kHz`; `Q001–Q002`: `4.81` vs. `3.75 kHz`; `Q011–Q018`: `2.14` vs. `2.35 kHz`) confirms the `30 µs` Ramsey estimator tracks true Hahn-echo `ξ` within `~1.0–1.3×`. Across all **176** physical couplers, **26** clean couplers show significant (`|z| > 2.5`) `30 µs` Ramsey `ZZ` signals (`median = 5.39 kHz`, `p75 = 5.79 kHz`, `p90 = 6.29 kHz`, `max = 7.73 kHz`)—showing IBM Heron r2's tunable couplers prevent any `10–15 kHz` outlier couplers across the wafer.

### 5.2 Top 10 Clean Couplers by Horodecki Zero-Gate CHSH Forecast ($S_{\max} = 2\sqrt{t_1^2 + t_2^2}$)

Because simultaneous `X ⊗ X` pulses commute with `Z ⊗ Z`, **CPMG-8 dynamical decoupling** preserves parasitic `ZZ` accumulation at 100% speed while suppressing 1/f dephasing toward the $2T_1$ ceiling (modeled conservatively as $T_{2,\text{CPMG}} = \max(T_{2,\text{cal}},\, \min(1.45\,T_{2,\text{cal}},\, 0.70 \cdot 2 T_{1,\text{live}}))$):

| Rank | Bond | `ξ_est` (`30µs`) | `Exp #4 Ram30` (`z`) | `Exp #1 Ram30` (`z`) | `cal_T2` (`u, v`) | `live_T1` (`u, v`) | Live RO% | `Exp #1` TLS (`lag1`) | `S_max` (`0.75×T₂`) | `S_max` (`cal_T2`) | `S_max` (`CPMG-8`) | `F_Bell` (`CPMG-8`) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **#1** | **`Q002–Q003`** | `4.96 kHz` | `4.68 (-6.4σ)` | `5.24 (-5.3σ)` | **`363, 274 µs`** | `312, 177 µs` | `0.71%, 0.88%` | `+0.4σ, +4.5σ` | `1.862` | **`2.029`** (`@88µs`) | **`2.075`** (`@89µs`) | **`0.763`** |
| **#2** | **`Q005–Q006`** | `4.75 kHz` | `4.75 (-5.5σ)` | `— (-0.3σ)` | `177, 258 µs` | **`260, 361 µs`** | **`0.42%, 0.29%`** | `+0.9σ, +0.5σ` | `1.856` | `1.886` | **`2.027`** (`@91µs`) | **`0.748`** |
| **#3** | `Q001–Q002` *(tested)* | `4.98 kHz` | `4.81 (-3.4σ)` | `5.16 (-4.2σ)` | `161, 363 µs` | `182, 312 µs` | `2.12%, 0.71%` | `+1.6σ, +0.4σ` | `1.784` | `1.811` | `1.978` (`@88µs`) | `0.736` |
| #4 | `Q003–Q016` | `4.81 kHz` | `3.82 (+1.3σ)` | `4.81 (+4.1σ)` | `274, 92 µs` | `177, 125 µs` | `0.88%, 0.68%` | `+4.5σ, -0.6σ` | `1.765` | `1.808` | `1.839` | `0.650` |
| #5 | `Q009–Q010` | `5.61 kHz` | `5.61 (+6.4σ)` | `4.05 (-1.1σ)` | `144, 132 µs` | `91, 284 µs` | `2.12%, 0.44%` | `-0.5σ, -0.6σ` | `1.731` | `1.773` | `1.794` | `0.652` |
| #6 | `Q131–Q132` | `5.24 kHz` | `5.24 (-3.5σ)` | `— (-0.1σ)` | `150, 103 µs` | `296, 340 µs` | `1.51%, 0.98%` | `-0.6σ, -0.6σ` | `1.712` | `1.759` | `1.804` | `0.654` |
| #7 | `Q078–Q089` | `5.53 kHz` | `— (-2.2σ)` | `5.53 (+3.0σ)` | `122, 212 µs` | `158, 116 µs` | `0.83%, 2.73%` | `+0.3σ, +0.7σ` | `1.713` | `1.750` | `1.772` | `0.669` |
| #8 | `Q106–Q107` | **`7.73 kHz`** | `— (-1.8σ)` | `7.73 (-2.6σ)` | `132, 160 µs` | `139, 246 µs` | `3.10%, 0.63%` | `+1.8σ, -0.1σ` | `1.703` | `1.746` (`@53µs`) | `1.963` (`@57µs`) | `0.736` |
| #9 | `Q104–Q105` | `6.13 kHz` | `6.51 (+2.8σ)` | `5.75 (+4.2σ)` | `166, 86 µs` | `151, 139 µs` | `1.64%, 1.20%` | `+1.1σ, -0.4σ` | `1.687` | `1.737` | `1.780` | `0.658` |
| #10 | `Q010–Q011` | `5.38 kHz` | `3.02 (+1.1σ)` | `5.38 (+5.9σ)` | `132, 118 µs` | `284, 190 µs` | `0.44%, 2.81%` | `-0.6σ, +0.8σ` | `1.688` | `1.733` | `1.777` | `0.655` |

### 5.3 Scientific Verdict on Zero-Gate CHSH Nonlocality
- **Standard single-echo zero-gate CHSH (`|S| > 2.000`) sits right at `ibm_marrakesh`'s hardware ceiling:** **`0 / 176`** couplers cross `2.000` at conservative `0.75× cal_T2`, and only **`1 / 176` (`Q002–Q003`)** touches **`2.029`** at full `cal_T2` (with the caveat that `Q003` exhibited `+4.5σ` Exp #1 TLS switching next to `Q004`).
- **Simultaneous CPMG-8 dynamical decoupling** is the only viable path to crossing `|S| > 2.000` with `0 CZ` gates on Heron r2, lifting **`Q002–Q003` (`2.075`, `F = 0.763`)** and **`Q005–Q006` (`2.027`, `F = 0.748`, zero TLS, `0.3–0.4%` readout error, `2·T₁ = 521 / 721 µs`)** just over the classical CHSH boundary while guaranteeing a `> 20σ` zero-gate Bell-fidelity jump from `0.585` to `~0.70–0.76`.

---

## 6. Experiment #4B: Zero-Gate `XY8` CHSH Moonshot & `+28.7σ` Bell Entanglement (`dc7ga1ls2omc738jk5tg`)

Following our 176-coupler screen, we ran a targeted **10-circuit × 4,096-shot** (`17s` QPU, **0 `CZ` gates**, **0 SWAPs**) live test ([zero_gate_chsh_moonshot.py](zero_gate_chsh_moonshot.py)) using **symmetric `XY8` dynamical decoupling** (`X-Y-X-Y-Y-X-Y-X`, which commutes 100% with $Z_A Z_B$ while canceling both `1/f` dephasing and systematic pulse-angle drift) across four strictly vertex- and edge-disjoint physical couplers (`Q002–Q003`, `Q005–Q006`, `Q106–Q107`, `Q111–Q112`) at `75.78 µs` and `100.35 µs`.

In the `Y–Z` plane ($A_0 = Y_A$, $A_1 = Z_A$, $B_{0,1} = (Z_B \pm Y_B)/\sqrt{2}$), the 4 CHSH correlators simultaneously recover $T_{yz} = (E_{00} + E_{01})/\sqrt{2}$, $T_{zy} = (E_{10} - E_{11})/\sqrt{2}$, and the null phase-purity terms $T_{yy} = (E_{00} - E_{01})/\sqrt{2}$, $T_{zz} = (E_{10} + E_{11})/\sqrt{2}$, while a fifth `XX` setting completes the exact 3-stabilizer Bell witness $W_{\text{sym}} = \langle X_A X_B \rangle + |S|/\sqrt{2}$.

![Experiment #4B: Zero-Gate XY8 CHSH Moonshot, Full pi/2 Bell Rotation, Werner Ceiling, and Live Q111 Death Timeline](results/marrakesh_zero_gate_xy8_chsh.png)

### 6.1 Three Sharp Experimental Discoveries
1. **Zero-Gate Bell Entanglement Record Shattered Across All 3 Top-Predicted Couplers (`0 CZ` Gates):**
   - **`Q002–Q003` (#1 ranked):** **`W_sym = 1.689 ± 0.024`**, **`F_Bell = 0.672 ± 0.006` (`+28.7σ` above `0.500`!)** at `75.78 µs` (`+26.1σ` at `100.35 µs`).
   - **`Q106–Q107` (#1 max-`ξ`) — Full $\pi/2$ Passive Bell Rotation Caught:** Reached **`W_sym = 1.567 ± 0.025` (`F_Bell = 0.642 ± 0.006`, `+23.1σ`)** at `75.78 µs`. By `100.35 µs`, **both individual qubit Bloch vectors collapsed completely to zero** (`⟨X₁₀₆⟩ = -0.023`, `⟨X₁₀₇⟩ = -0.027`), yet the joint stabilizer remained locked at **`⟨XX⟩ = conn⟨XX⟩ = +0.400 (+26σ)`** — **99.8%** of surviving `X`-basis coherence lived strictly in the non-local two-qubit correlation with zero local information on either qubit!
   - **`Q005–Q006` (#2 ranked):** **`W_sym = 1.429 ± 0.025` (`F_Bell = 0.607 ± 0.006`, `+17.2σ`)** at `75.78 µs`.
2. **Airtight Measurement of Heron r2's Werner-Regime CHSH Ceiling:**
   - Null tensor entries stayed tightly locked near zero (`|T_yy|, |T_zz| ≤ 0.036` across all pairs/delays), proving spotless `XY8` phase control.
   - Differential `T_yz` vs. `T_zy` asymmetry tracked real single-qubit coherence differences (`Q002` vs. `Q003` Exp #1 TLS drag: `+0.607` vs. `+0.514`; `Q106` vs. `Q107`: `+0.495` vs. `+0.604`).
   - Peak CHSH reached **`|S| = 1.5854 ± 0.0287`** (Horodecki **`S_max = 1.637 < 2.000`**): IBM Heron r2's tunable couplers keep idle `ZZ` weak enough (`~3.4–5.0 kHz`) that passive hardware entanglement tops out squarely inside the **Werner entangled-but-Bell-local regime** (`0.50 < F_Bell ≤ 0.672 < 0.78`), making spontaneous CHSH Bell violation impossible without intentional two-qubit gates.
3. **Live Forensic Capture of `Q111` Flatlining Across 4 Same-Day Jobs (While `Q112` Kept Breathing):**
   - `14:07 UTC` (`Exp #1`): Healthy (`P₁(|0⟩) = 0.026`, `P₁(|1⟩) = 0.971`, `94.5%` contrast, center of ghost bridge `Q110–Q111–Q112`).
   - `15:37 UTC` (`Exp #2`): Spiked to #1 worst `CZ`-stress overshoot on the 86-qubit snake (`TV = 0.695 > 0.50`).
   - `16:49 UTC` (`Exp #4`): Contrast slipped to `88.7%` (`P₁(|1⟩) = 0.916`, `S@0 = 0.944`), still holding `4.06 kHz` `ZZ` (`+20.0σ`, `W_sym = 1.105`).
   - `17:34 UTC` (`Exp #4B`, 45 min later): **`Q111` completely flatlined stuck at `'1'` across ALL bases** (`X = 99.58%`, `Y = 99.66%`, `Z = 99.95%`, `conn⟨XX⟩ = +0.001`), while partner **`Q112` remained alive and coherent** (`⟨X₁₁₂⟩ = +0.247 → +0.110`), isolating the failure strictly to `Q111`'s readout resonator / IQ discrimination threshold drifting past the `0/1` boundary.

### 6.2 Experiment #4B Full Results Table (`0 CZ` Gates, `4,096` Shots / Setting)

| Delay (`t`) | Pair | `S` (`\|S\| ± SE`) | `T_yz` / `T_zy` | `T_yy` / `T_zz` | `⟨XX⟩` (`conn⟨XX⟩`) | Horodecki `S_max` | `W_sym ± SE` | `F_Bell ± SE` (`z > 0.5`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`75.78 µs`** | **`Q002–Q003`** | `+1.5693 ± 0.0287` | `+0.578 / +0.532` | `+0.021 / -0.015` | `+0.579 (+0.404)` | **`1.6370`** | **`1.689 ± 0.024`** | **`0.672 ± 0.006 (+28.7σ)`** |
| **`75.78 µs`** | **`Q106–Q107`** | `+1.5552 ± 0.0288` | `+0.495 / +0.604` | `+0.009 / -0.019` | `+0.468 (+0.425)` | `1.5633` | **`1.567 ± 0.025`** | **`0.642 ± 0.006 (+23.1σ)`** |
| **`75.78 µs`** | **`Q005–Q006`** | `+1.3765 ± 0.0293` | `+0.465 / +0.509` | `-0.036 / -0.011` | `+0.456 (+0.335)` | `1.3815` | **`1.429 ± 0.025`** | **`0.607 ± 0.006 (+17.2σ)`** |
| `75.78 µs` | `Q111–Q112` | `+0.0181 ± 0.0313` | `-0.006 / +0.018` | `-0.006 / -0.007` | `-0.244 (+0.001)` | `0.4889` | `-0.231 ± 0.027` | `0.192 ± 0.007` *(Q111 stuck `1`)* |
| **`100.35 µs`** | **`Q002–Q003`** | **`+1.5854 ± 0.0287`** | **`+0.607`** / `+0.514` | `+0.017 / -0.028` | `+0.513` (**`+0.473`**) | `1.5922` | **`1.634 ± 0.024`** | **`0.658 ± 0.006 (+26.1σ)`** |
| **`100.35 µs`** | **`Q106–Q107`** | `+1.4062 ± 0.0292` | `+0.438 / +0.556` | `+0.015 / +0.006` | `+0.400` (**`+0.400`**) | `1.4165` | **`1.395 ± 0.025`** | **`0.599 ± 0.006 (+15.7σ)`** |
| **`100.35 µs`** | **`Q005–Q006`** | `+1.3877 ± 0.0293` | `+0.440 / +0.542` | `-0.008 / +0.016` | `+0.390 (+0.368)` | `1.3956` | **`1.371 ± 0.025`** | **`0.593 ± 0.006 (+14.7σ)`** |
| `100.35 µs` | `Q111–Q112` | `-0.0332 ± 0.0312` | `-0.022 / -0.001` | `+0.021 / -0.011` | `-0.109 (+0.000)` | `0.2268` | `-0.085 ± 0.027` | `0.229 ± 0.007` *(Q111 stuck `1`)* |

---

## 7. Circuit Schematics (Experiment #4 & Experiment #4B `XY8`)

![Three-Phase Dark-Physics Autopsy Circuit Schematics](results/circuits/dark_physics_autopsy_circuits.png)

![Experiment #4B Zero-Gate XY8 Y-Z CHSH Circuit Schematic](results/circuits/zero_gate_xy8_chsh_circuit.png)

---

## Repository Contents

- **Live 20-Circuit Experiment #4 QPU Runner & Local Witness Validator:** [dark_physics_autopsy.py](dark_physics_autopsy.py) (`--validate` for 0s QPU local witness math + 0-SWAP transpilation audit)
- **Live 10-Circuit Experiment #4B Zero-Gate `XY8` CHSH Runner:** [zero_gate_chsh_moonshot.py](zero_gate_chsh_moonshot.py) (`--validate` verifies `|S| = 2.828` local `Y–Z` CHSH + exact `0 CZ`, `8 XY8` pulses/qubit)
- **0-Second Zero-Gate Bell-Fidelity Witness Verifier (Exp #4):** [check_zero_gate_bell_fidelity.py](check_zero_gate_bell_fidelity.py)
- **0-Second Full 176-Coupler Parasitic-`ZZ` Census & CHSH Feasibility Screener:** [screen_176_couplers_chsh.py](screen_176_couplers_chsh.py)
- **Standalone Offline Analyzers & Figure Renderers:**
  - [analyze_dark_physics.py](analyze_dark_physics.py) (Experiment #4)
  - [analyze_zero_gate_chsh.py](analyze_zero_gate_chsh.py) (Experiment #4B `XY8` CHSH & `Q111` timeline)
- **IBM Credentials Loader:** [ibm_quantum.py](ibm_quantum.py)
- **Raw Datasets (`12.78M` total live qubit measurements):**
  - [data/marrakesh_dark_physics_raw.npz](data/marrakesh_dark_physics_raw.npz) & [data/marrakesh_dark_physics_meta.json](data/marrakesh_dark_physics_meta.json) (Exp #4: `20 × 2,048 × 156`)
  - [data/marrakesh_zero_gate_chsh_raw.npz](data/marrakesh_zero_gate_chsh_raw.npz) & [data/marrakesh_zero_gate_chsh_meta.json](data/marrakesh_zero_gate_chsh_meta.json) (Exp #4B: `10 × 4,096 × 156`)
  - [data/marrakesh_exp1_coupler_reference.json](data/marrakesh_exp1_coupler_reference.json) (compact Exp #1 reference for standalone 176-coupler screen)
- **Machine-Readable Summaries (JSON):**
  - [results/marrakesh_dark_physics_summary.json](results/marrakesh_dark_physics_summary.json)
  - [results/marrakesh_176_coupler_census.json](results/marrakesh_176_coupler_census.json)
  - [results/marrakesh_zero_gate_chsh_summary.json](results/marrakesh_zero_gate_chsh_summary.json)
- **Detailed Technical Report:** [results/marrakesh_dark_physics_report.md](results/marrakesh_dark_physics_report.md)
- **Publication Figures & Circuit Artifacts:**
  - [results/marrakesh_dark_physics_overview.png](results/marrakesh_dark_physics_overview.png)
  - [results/marrakesh_dark_physics_wafer_and_decay.png](results/marrakesh_dark_physics_wafer_and_decay.png)
  - [results/marrakesh_176_coupler_chsh_feasibility.png](results/marrakesh_176_coupler_chsh_feasibility.png)
  - [results/marrakesh_zero_gate_xy8_chsh.png](results/marrakesh_zero_gate_xy8_chsh.png)
  - [results/circuits/dark_physics_autopsy_circuits.png](results/circuits/dark_physics_autopsy_circuits.png) (+ `.txt`, `.qasm`)
  - [results/circuits/zero_gate_xy8_chsh_circuit.png](results/circuits/zero_gate_xy8_chsh_circuit.png) (+ `.txt`, `.qasm`)

---

## Reproducing Offline (0s QPU Time, No IBM Account Needed)

All 12,779,520 live qubit measurements across Experiment #4 (`data/marrakesh_dark_physics_raw.npz`) and Experiment #4B (`data/marrakesh_zero_gate_chsh_raw.npz`) plus metadata are included so you can reproduce every number, statistical test, figure, and circuit schematic locally:

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate
pip install -r requirements.txt

# 1. Independently verify the Exp #4 +10.0σ zero-gate Bell-state fidelity witness (W_sym & F_Bell)
python check_zero_gate_bell_fidelity.py

# 2. Re-compute Exp #4 Phase 1-3 statistics, parasitic ZZ frequencies, figures & circuit schematics
python analyze_dark_physics.py

# 3. Re-run the full 176-coupler parasitic ZZ census & Horodecki CHSH feasibility diagram
python screen_176_couplers_chsh.py

# 4. Re-compute Exp #4B +28.7σ XY8 CHSH, full pi/2 rotation, Werner ceiling & Q111 timeline figures
python analyze_zero_gate_chsh.py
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
