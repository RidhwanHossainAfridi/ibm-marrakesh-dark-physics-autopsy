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

## 2. Phase 2 Full `40 µs` & `80 µs` Witness Breakdown (Both `YZY` and `ZYZ`)

### 2.1 `t = 40 µs` (20 µs + Echo + 20 µs, 0 CZs)

| Triad (`A-B-C`) | `⟨XXX⟩` | `⟨X_A X_B⟩` | `⟨X_B X_C⟩` | `W₂(AB, YZ)` | `W₂(AB, ZY)` | `W₂(BC, ZY)` | `W₂(BC, YZ)` | `W₃(A\|BC)` | `W₃(AB\|C)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ghost_Q007_009` (`007-008-009`) | `+0.301` | `+0.340` | `+0.438` | `0.619 ± 0.030` | `0.576 ± 0.030` | `0.729 ± 0.029` | `0.640 ± 0.029` | `0.580 ± 0.030` | `0.591 ± 0.030` |
| `ghost_Q087_107` (`087-097-107`) | `+0.297` | `+0.342` | `+0.397` | `0.643 ± 0.030` | `0.531 ± 0.030` | `0.704 ± 0.029` | `0.641 ± 0.030` | `0.598 ± 0.030` | `0.604 ± 0.030` |
| `ghost_Q110_112` (`110-111-112`) | `+0.295` | `+0.340` | `+0.448` | `0.562 ± 0.030` | `0.583 ± 0.030` | `0.814 ± 0.029` | `0.739 ± 0.029` | `0.517 ± 0.030` | `0.661 ± 0.029` |
| `ghost_Q131_151` (`131-138-151`) | `+0.260` | `+0.460` | `+0.277` | `0.741 ± 0.029` | `0.716 ± 0.029` | `0.462 ± 0.030` | `0.531 ± 0.030` | `0.541 ± 0.030` | `0.444 ± 0.030` |
| `cz_defect_Q029` (`028-029-030`) | `+0.052` | `+0.027` | `+0.034` | `0.210 ± 0.031` | `0.094 ± 0.031` | `0.095 ± 0.031` | `0.142 ± 0.031` | `0.234 ± 0.031` | `0.112 ± 0.031` |
| `cz_defect_Q102` (`101-102-103`) | `+0.035` | `+0.127` | `+0.111` | `0.171 ± 0.031` | `0.162 ± 0.031` | `0.241 ± 0.031` | `0.255 ± 0.031` | `0.079 ± 0.031` | `0.165 ± 0.031` |
| `clean_ctrl_1` (`000-001-002`) | `+0.123` | `+0.087` | **`+0.620`** | `0.104 ± 0.031` | `0.184 ± 0.031` | **`0.992 ± 0.027`** | **`0.969 ± 0.027`** | `0.141 ± 0.031` | `0.495 ± 0.030` |
| `clean_ctrl_2` (`012-011-018`) | `+0.224` | `+0.353` | `+0.272` | `0.614 ± 0.030` | `0.586 ± 0.030` | `0.410 ± 0.031` | `0.436 ± 0.030` | `0.485 ± 0.030` | `0.361 ± 0.031` |

### 2.2 `t = 80 µs` (40 µs + Echo + 40 µs, 0 CZs)

| Triad (`A-B-C`) | `⟨XXX⟩` | `conn⟨Y_A Z_B⟩` (`z`) | `conn⟨Z_B Y_C⟩` (`z`) | `W₂(BC, ZY)` | `W₃(AB\|C)` |
|---|---:|---:|---:|---:|---:|
| `ghost_Q007_009` (`007-008-009`) | `+0.142` | `+0.288 (+13.6σ)` | `+0.352 (+17.0σ)` | `0.482 ± 0.030` | `0.490 ± 0.030` |
| `ghost_Q087_107` (`087-097-107`) | `+0.167` | `+0.327 (+15.6σ)` | `+0.381 (+18.7σ)` | `0.564 ± 0.030` | `0.549 ± 0.030` |
| `ghost_Q110_112` (`110-111-112`) | `+0.120` | `+0.270 (+12.7σ)` | **`+0.405 (+20.0σ)`** | `0.533 ± 0.030` | `0.521 ± 0.030` |
| `ghost_Q131_151` (`131-138-151`) | `+0.129` | `+0.319 (+15.2σ)` | `+0.159 (+7.3σ)` | `0.254 ± 0.031` | `0.287 ± 0.031` |
| `cz_defect_Q029` (`028-029-030`) | `+0.013` | `+0.134 (+6.1σ)` | `+0.043 (+1.9σ)` | `0.044 ± 0.031` | `0.054 ± 0.031` |
| `cz_defect_Q102` (`101-102-103`) | `+0.030` | `+0.069 (+3.1σ)` | `+0.103 (+4.7σ)` | `0.153 ± 0.031` | `0.133 ± 0.031` |
| `clean_ctrl_1` (`000-001-002`) | `-0.009` | `+0.004 (+0.2σ)` | **`+0.536 (+28.7σ)`** | **`0.918 ± 0.028`** | `0.543 ± 0.029` |
| `clean_ctrl_2` (`012-011-018`) | `+0.044` | `+0.281 (+13.2σ)` | `+0.142 (+6.5σ)` | `0.175 ± 0.031` | `0.179 ± 0.031` |

---

## 3. Follow-Up Prediction for Certifying Zero-Gate Entanglement (`W₂ > 1.000`)

On `Q001–Q002` ($\xi \approx 3.75\text{ kHz}$), `⟨XX⟩` fell from `~0.95` at `t = 0` to `0.620` at `40 µs` and `0.384` at `80 µs`, implying an effective pair dephasing rate $1/T_{2,\text{pair}} \approx 0.0119\text{ µs}^{-1}$ ($T_{2,\text{pair}} \approx 84\text{ µs}$). Because $\sin(\pi \xi t)$ grows linearly at small $t$ while $e^{-t/T_{2,\text{pair}}}$ decays more slowly, evaluating $W_2(t) \approx V_0 [e^{-t/T_{2,\text{pair}}} + e^{-t/T_{2,C}}\sin(\pi \xi t)]$ peaks around **`t ≈ 15–25 µs`** at **`W₂ ≈ 1.03–1.08`**—making a targeted short-delay 2-qubit Hahn-echo sweep on `Q001–Q002` and `Q111–Q112` a prime ~5s QPU follow-up test.
