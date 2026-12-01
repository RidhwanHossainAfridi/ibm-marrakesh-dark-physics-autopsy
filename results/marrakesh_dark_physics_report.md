# Technical Forensics Report — Experiment #4: The Dark-Physics Autopsy (`ibm_marrakesh`)

- **Backend:** `ibm_marrakesh` (156-qubit Heron r2, `dt = 4 ns`, `alignment = 16 dt`)
- **IBM Quantum Job ID:** `dc7fl62nj2vs73dodmj0`
- **Execution Timestamp (UTC):** `2026-12-01T16:49:51Z`
- **Software Versions:** `qiskit 2.6.2`, `qiskit-ibm-runtime 0.52.1`
- **Batch & Quota:** `20 circuits × 2,048 shots` (`6,389,760` qubit measurements), **15s QPU billed** (`0.23706 RU`)

---

## 1. Transpilation & Pulse Integrity Audit (`optimization_level = 0`, `routing_method = "none"`)

Every circuit was bound strictly to physical qubits (`initial_layout = list(range(156))`) with zero routing or gate cancellation:

| Circuit Name | Phase | Depth | `CZ` Count | `Delay` Count | `√X` Count | `X` Count | Verification |
|---|---|---:|---:|---:|---:|---:|---|
| `p1_iso_B0` | Phase 1 | 8 | `0` | 26 | 34 | 0 | Exact 0-CZ |
| `p1_iso_B1` | Phase 1 | 8 | `0` | 26 | 34 | 9 | Exact 0-CZ (`B = \|1⟩`) |
| `p1_iso_Bplus_Z` | Phase 1 | 8 | `0` | 26 | 43 | 0 | Exact 0-CZ (`B = \|+⟩`, Z-meas) |
| `p1_iso_Bplus_X` | Phase 1 | 8 | `0` | 26 | 52 | 0 | Exact 0-CZ (`B = \|+⟩`, X-meas) |
| `p1_iso_Becho_X` | Phase 1 | 10 | `0` | 52 | 52 | 9 | Exact 0-CZ (midpoint `X` on `B`) |
| `p1_fullchip_ram30` | Phase 1 | 8 | `0` | 156 | 312 | 0 | Exact 156q Exp #1 replica |
| `p2_t40_XXX` | Phase 2 | 10 | `0` | 48 | 48 | 24 | Exact 0-CZ Hahn echo (`40 µs`) |
| `p2_t40_YZY` | Phase 2 | 11 | `0` | 48 | 40 | 24 | Exact 0-CZ Hahn echo (`40 µs`) |
| `p2_t40_ZYZ` | Phase 2 | 11 | `0` | 48 | 32 | 24 | Exact 0-CZ Hahn echo (`40 µs`) |
| `p2_t80_XXX` | Phase 2 | 10 | `0` | 48 | 48 | 24 | Exact 0-CZ Hahn echo (`80 µs`) |
| `p2_t80_YZY` | Phase 2 | 11 | `0` | 48 | 40 | 24 | Exact 0-CZ Hahn echo (`80 µs`) |
| `p2_t80_ZYZ` | Phase 2 | 11 | `0` | 48 | 32 | 24 | Exact 0-CZ Hahn echo (`80 µs`) |
| `p2_t80_NNN_XX` | Phase 2 | 10 | `0` | 32 | 32 | 16 | Exact 0-CZ NNN control (`B = \|0⟩`) |
| `p2_t80_NNN_YZ` | Phase 2 | 11 | `0` | 32 | 24 | 16 | Exact 0-CZ NNN control (`B = \|0⟩`) |
| `p3_cz0_norm` | Phase 3 | 2 | `0` | 0 | 0 | 16 | Exact `0` CZ baseline (`\|11⟩`) |
| `p3_cz0_flip` | Phase 3 | 3 | `0` | 0 | 0 | 32 | Exact `0` CZ flip (`X·X`) |
| `p3_cz12_norm` | Phase 3 | 14 | `96` | 0 | 0 | 16 | Exact `12 × 8` bonds |
| `p3_cz12_flip` | Phase 3 | 15 | `96` | 0 | 0 | 32 | Exact `12 × 8` bonds + flip |
| `p3_cz24_norm` | Phase 3 | 26 | `192` | 0 | 0 | 16 | Exact `24 × 8` bonds |
| `p3_cz24_flip` | Phase 3 | 27 | `192` | 0 | 0 | 32 | Exact `24 × 8` bonds + flip |

---

## 2. Certified Zero-Gate 2-Qubit Bell-Fidelity Witness (All 16 Physical Bonds)

Evaluated via $\Pi_s = \frac{1}{4}(I + X_A X_B + s Y_A Z_B + s Z_A Y_B)$ with $W_{\text{sym}} = \langle X_A X_B \rangle + s(\langle Y_A Z_B \rangle + \langle Z_A Y_B \rangle) \le 1.000 \iff F_{\text{Bell}} \le 0.500$ for all separable states.

### 2.1 `t = 40 µs` (20 µs + Echo + 20 µs, `0 CZ` Gates)

| Bond (`Triad`) | `⟨XX⟩` | `⟨YZ⟩` | `⟨ZY⟩` | `W_sym ± SE` | `F_Bell ± SE` | Significance (`> 1.000`) |
|---|---:|---:|---:|---:|---:|---:|
| **`Q001–Q002`** (`clean_ctrl_1[B-C]`) | `+0.620` | `+0.349` | `+0.372` | **`1.341 ± 0.034`** | **`0.585 ± 0.008`** | **`+10.0σ` (ENTANGLED)** |
| **`Q111–Q112`** (`ghost_Q110_112[B-C]`) | `+0.448` | `+0.291` | `+0.366` | **`1.105 ± 0.036`** | **`0.526 ± 0.009`** | **`+3.0σ` (ENTANGLED)** |
| `Q131–Q138` (`ghost_Q131_151[A-B]`) | `+0.460` | `+0.281` | `+0.256` | `0.997 ± 0.036` | `0.499 ± 0.009` | `-0.1σ` |
| `Q097–Q107` (`ghost_Q087_107[B-C]`) | `+0.397` | `+0.243` | `+0.307` | `0.947 ± 0.036` | `0.487 ± 0.009` | `-1.5σ` |
| `Q008–Q009` (`ghost_Q007_009[B-C]`) | `+0.438` | `+0.201` | `+0.290` | `0.930 ± 0.036` | `0.482 ± 0.009` | `-1.9σ` |
| `Q007–Q008` (`ghost_Q007_009[A-B]`) | `+0.340` | `+0.279` | `+0.236` | `0.855 ± 0.037` | `0.464 ± 0.009` | `-3.9σ` |
| `Q012–Q011` (`clean_ctrl_2[A-B]`) | `+0.353` | `+0.262` | `+0.233` | `0.848 ± 0.037` | `0.462 ± 0.009` | `-4.2σ` |
| `Q087–Q097` (`ghost_Q087_107[A-B]`) | `+0.342` | `+0.301` | `+0.189` | `0.832 ± 0.037` | `0.458 ± 0.009` | `-4.6σ` |
| `Q110–Q111` (`ghost_Q110_112[A-B]`) | `+0.340` | `+0.222` | `+0.243` | `0.805 ± 0.037` | `0.451 ± 0.009` | `-5.3σ` |
| `Q138–Q151` (`ghost_Q131_151[B-C]`) | `+0.277` | `+0.254` | `+0.185` | `0.716 ± 0.037` | `0.429 ± 0.009` | `-7.7σ` |
| `Q011–Q018` (`clean_ctrl_2[B-C]`) | `+0.272` | `+0.163` | `+0.138` | `0.573 ± 0.038` | `0.393 ± 0.009` | `-11.4σ` |
| `Q102–Q103` (`cz_defect_Q102[B-C]`) | `+0.111` | `+0.144` | `+0.130` | `0.385 ± 0.038` | `0.346 ± 0.009` | `-16.2σ` |
| `Q028–Q029` (`cz_defect_Q029[A-B]`) | `+0.027` | `+0.183` | `+0.066` | `0.276 ± 0.038` | `0.319 ± 0.010` | `-19.0σ` |
| `Q101–Q102` (`cz_defect_Q102[A-B]`) | `+0.127` | `+0.044` | `+0.035` | `0.206 ± 0.038` | `0.302 ± 0.010` | `-20.8σ` |
| `Q029–Q030` (`cz_defect_Q029[B-C]`) | `+0.034` | `+0.107` | `+0.061` | `0.202 ± 0.038` | `0.301 ± 0.010` | `-20.9σ` |
| **`Q000–Q001`** (`clean_ctrl_1[A-B]`, cold ctrl) | `+0.087` | `+0.018` | `+0.097` | **`0.201 ± 0.038`** | **`0.300 ± 0.010`** | **`-20.9σ`** |

### 2.2 `t = 80 µs` (40 µs + Echo + 40 µs, `0 CZ` Gates)

| Bond (`Triad`) | `⟨XX⟩` | `⟨YZ⟩` | `⟨ZY⟩` | `W_sym ± SE` | `F_Bell ± SE` | Significance (`> 1.000`) |
|---|---:|---:|---:|---:|---:|---:|
| **`Q001–Q002`** (`clean_ctrl_1[B-C]`) | `+0.384` | `+0.342` | `+0.534` | **`1.260 ± 0.035`** | **`0.565 ± 0.009`** | **`+7.5σ` (ENTANGLED)** |
| `Q131–Q138` (`ghost_Q131_151[A-B]`) | `+0.210` | `+0.320` | `+0.241` | `0.771 ± 0.037` | `0.443 ± 0.009` | `-6.2σ` |
| `Q097–Q107` (`ghost_Q087_107[B-C]`) | `+0.183` | `+0.130` | `+0.382` | `0.694 ± 0.037` | `0.424 ± 0.009` | `-8.3σ` |
| `Q111–Q112` (`ghost_Q110_112[B-C]`) | `+0.132` | `+0.137` | `+0.401` | `0.670 ± 0.037` | `0.417 ± 0.009` | `-8.9σ` |
| `Q008–Q009` (`ghost_Q007_009[B-C]`) | `+0.134` | `+0.146` | `+0.349` | `0.628 ± 0.037` | `0.407 ± 0.009` | `-10.0σ` |
| **`Q000–Q001`** (`clean_ctrl_1[A-B]`, cold ctrl) | `+0.011` | `+0.005` | `+0.037` | **`0.053 ± 0.038`** | **`0.263 ± 0.010`** | **`-24.8σ`** |

---

## 3. Referee Audit: Zero-Delay Readout Crosstalk & Single-Qubit Marginals

### 3.1 Zero-Delay Readout Independence Audit

| Pair | `Exp #1 zero_0us` (`r`, `z`) | `Exp #1 one_0us` (`r`, `z`) | `Exp #4 p1_iso_B0` (`r`, `z`) | `Exp #4 p3_cz0_norm` (`r`, `z`) |
|---|---:|---:|---:|---:|
| **`Q001–Q002`** | `-0.0098 (-0.44σ)` | `-0.0140 (-0.63σ)` | `+0.0279 (+1.26σ)` | `+0.0064 (+0.29σ)` |
| **`Q111–Q112`** | `+0.0238 (+1.08σ)` | `+0.0026 (+0.12σ)` | `+0.0219 (+0.99σ)` | `-0.0159 (-0.72σ)` |
| `Q000–Q001` | `-0.0060 (-0.27σ)` | `-0.0101 (-0.46σ)` | `-0.0037 (-0.17σ)` | `-0.0234 (-1.06σ)` |

### 3.2 Unitary Entanglement Growth (`Q001–Q002` Single-Qubit Marginals vs. Connected Correlators)

- **At `40 µs`:** `⟨X₁⟩ = +0.596`, `⟨X₂⟩ = +0.765` → product `+0.456` vs. measured **`⟨X₁ X₂⟩ = +0.620`** (`conn⟨X₁ X₂⟩ = +0.165`); `⟨Y₁⟩ = -0.105, ⟨Z₂⟩ = -0.044` (`conn⟨Y₁ Z₂⟩ = +0.344`); `⟨Z₁⟩ = +0.029, ⟨Y₂⟩ = +0.036` (`conn⟨Z₁ Y₂⟩ = +0.371`).
- **At `80 µs`:** `⟨X₁⟩ = +0.271`, `⟨X₂⟩ = +0.465` → product `+0.126` vs. measured **`⟨X₁ X₂⟩ = +0.384`** (**`conn⟨X₁ X₂⟩ = +0.258`**); `conn⟨Y₁ Z₂⟩ = +0.343`; **`conn⟨Z₁ Y₂⟩ = +0.536` (`+28.7σ`)**.
- **Horodecki CHSH Context:** With $T_{xx} = 0.620$ and $T_{zy} = 0.372$ at `40 µs`, the Horodecki maximum CHSH value is $S_{\max} = 2\sqrt{t_1^2 + t_2^2} \approx 1.45 < 2.0$ (`1.32` at `80 µs`). Thus `Q001–Q002` certifies genuine zero-gate quantum entanglement (`F_Bell = 0.585 ± 0.008 > 0.500`, `+10.0σ`) inside the Werner entangled-but-CHSH-local window.

---

## 4. Full 176-Coupler Parasitic `ZZ` Census & Zero-Gate CHSH Feasibility Audit

Using [screen_176_couplers_chsh.py](../screen_176_couplers_chsh.py) across `Exp #1 ramsey_10us`, `Exp #1 ramsey_30us`, and `Exp #4 p1_fullchip_ram30` (with exact 4-qubit cancellation $\sin^2(\pi\xi_{uv} t) = \text{conn}\langle X_u X_v\rangle / \langle X_u X_v\rangle$):

### 4.1 Cross-Validation vs. Experiment #4 Ground-Truth Hahn-Echo `ξ`

| Bond | Hahn-Echo GT (`kHz`) | `Exp #4 Ram30` (`kHz`, `z`) | `Exp #1 Ram30` (`kHz`, `z`) | `cal_T2 (u, v)` (`µs`) |
|---|---:|---:|---:|---:|
| `Q111–Q112` | `4.06` | `4.12 (+0.9σ)` | `— (+0.3σ)` | `93, 182` |
| `Q001–Q002` | `3.75` | `4.81 (-3.4σ)` | `5.16 (-4.2σ)` | `161, 363` |
| `Q011–Q012` | `3.43` | `— (-0.9σ)` | `5.66 (+5.2σ)` | `118, 97` |
| `Q138–Q151` | `3.38` | `5.29 (-2.7σ)` | `— (+2.8σ)` | `182, 41` |
| `Q110–Q111` | `3.28` | `4.75 (+1.5σ)` | `— (+0.6σ)` | `157, 93` |
| `Q131–Q138` | `3.22` | `5.38 (+5.3σ)` | `4.36 (-3.2σ)` | `150, 182` |
| `Q011–Q018` | `2.35` | `2.14 (-0.3σ)` | `4.50 (-2.0σ)` | `118, 57` |
| `Q000–Q001` | `0.00` | `— (+0.8σ)` | `3.95 (+1.1σ)` | `35, 161` |

### 4.2 Chip-Wide Summary (`results/marrakesh_176_coupler_census.json`)
- **Total physical couplers screened:** `176` (`26` clean couplers with `|z| > 2.5` at `30 µs`).
- **Clean `ξ` distribution (`30 µs` Ramsey):** `median = 5.39 kHz`, `p75 = 5.79 kHz`, `p90 = 6.29 kHz`, `max = 7.73 kHz` (`Q106–Q107`).
- **Couplers forecast to clear zero-gate CHSH `|S| > 2.000`:**
  - Conservative single Hahn echo (`0.75× cal_T2`): **`0 / 176`**
  - Full calibrated single Hahn echo (`cal_T2`): **`1 / 176`** — **`Q002–Q003`** (`S_cal = 2.029 @ 88 µs`, `F = 0.751`; note `Q003` had `+4.5σ` Exp #1 TLS switching)
  - CPMG-8 dynamical decoupling (`max(cal_T2, min(1.45×cal_T2, 0.70×2·live_T1))`): **`2 / 176`** — **`Q002–Q003`** (`S = 2.075 @ 89 µs`, `F = 0.763`) and **`Q005–Q006`** (`S = 2.027 @ 91 µs`, `F = 0.748`, zero TLS, `RO = 0.42% / 0.29%`, `2·live_T1 = 521 / 721 µs`).

---

## 5. Experiment #4B Live Execution: Zero-Gate `XY8` CHSH Moonshot (`dc7ga1ls2omc738jk5tg`)

- **Execution Timestamp (UTC):** `2026-12-01T17:34:24Z`
- **Batch & Billing:** `10 circuits × 4,096 shots` (`6,389,760` qubit measurements), **17s QPU billed** (`85s / 600s` cumulative, `515s` remaining)
- **Transpilation Audit (`opt = 0`):** **0 SWAPs**, **0 `CZ`s**, exact `72` delays (`9` segments × `8` active qubits) and `64` native `X` pulses (`8 XY8` pulses/qubit) across all 10 circuits; actual hardware delays `75.776 µs` and `100.352 µs`.

### 5.1 Correlation Tensor & Single-Qubit Marginal Audit

| Delay | Pair | `⟨X_A⟩` / `⟨X_B⟩` | `⟨XX⟩` | `conn⟨XX⟩` (`non-local %`) | `T_yz` / `T_zy` | `T_yy` / `T_zz` | `\|S\| ± SE` | `S_Horodecki` | `F_Bell ± SE` (`z`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `75.78 µs` | `Q002–Q003` | `+0.446 / +0.392` | `+0.579` | `+0.404` (`69.8%`) | `+0.578 / +0.532` | `+0.021 / -0.015` | `1.5693 ± 0.0287` | **`1.6370`** | **`0.672 ± 0.006 (+28.7σ)`** |
| `75.78 µs` | `Q106–Q107` | `+0.178 / +0.238` | `+0.468` | `+0.425` (`90.8%`) | `+0.495 / +0.604` | `+0.009 / -0.019` | `1.5552 ± 0.0288` | `1.5633` | **`0.642 ± 0.006 (+23.1σ)`** |
| `75.78 µs` | `Q005–Q006` | `+0.312 / +0.388` | `+0.456` | `+0.335` (`73.5%`) | `+0.465 / +0.509` | `-0.036 / -0.011` | `1.3765 ± 0.0293` | `1.3815` | **`0.607 ± 0.006 (+17.2σ)`** |
| `100.35 µs` | `Q002–Q003` | `+0.234 / +0.168` | `+0.513` | **`+0.473`** (`92.2%`) | **`+0.607`** / `+0.514` | `+0.017 / -0.028` | **`1.5854 ± 0.0287`** | `1.5922` | **`0.658 ± 0.006 (+26.1σ)`** |
| `100.35 µs` | `Q106–Q107` | **`-0.023 / -0.027`** | `+0.400` | **`+0.400 (99.8%)`** | `+0.438 / +0.556` | `+0.015 / +0.006` | `1.4062 ± 0.0292` | `1.4165` | **`0.599 ± 0.006 (+15.7σ)`** |
| `100.35 µs` | `Q005–Q006` | `+0.123 / +0.180` | `+0.390` | `+0.368` (`94.4%`) | `+0.440 / +0.542` | `-0.008 / +0.016` | `1.3877 ± 0.0293` | `1.3956` | **`0.593 ± 0.006 (+14.7σ)`** |

### 5.2 Live Four-Job Failure Forensics on `Q111` (3.5-Hour Span)

| Stage (UTC) | Job ID | `Q111` State | Partner `Q112` State |
|---|---|---|---|
| `Exp #1` (`14:07Z`) | `dc7d6dls2omc738jf94g` | Healthy: `P₁(\|0⟩) = 0.026`, `P₁(\|1⟩) = 0.971` (`94.5%` contrast) | Healthy (`P₁(\|0⟩) = 0.007`, `P₁(\|1⟩) = 0.985`) |
| `Exp #2` (`15:37Z`) | `dc7ej76q4uuc73ad4ltg` | #1 worst `CZ`-stress overshoot on 86q snake (`TV = 0.695 > 0.50`) | Normal |
| `Exp #4` (`16:49Z`) | `dc7fl62nj2vs73dodmj0` | Contrast slipped to `88.7%` (`P₁(\|1⟩) = 0.916`, `S@0 = 0.944`), still `4.06 kHz` `ZZ` | Coherent (`W_sym = 1.105 / +3.0σ`) |
| `Exp #4B` (`17:34Z`) | `dc7ga1ls2omc738jk5tg` | **Stuck at `'1'` in all bases:** `X = 99.58%`, `Y = 99.66%`, `Z = 99.95%` (`conn⟨XX⟩ = +0.001`) | **Alive & coherent:** `⟨X₁₁₂⟩ = +0.247 → +0.110`, `P₁(Y/Z) = 49.5%` |


