# SCIENTIFIC_VALIDATION_REPORT.md

**Project:** Topology Versus Boundary Resonance in Nonlinear Phonon Thermal Rectification  
**Checkpoint commit:** `6670a85` (`C:\anti\phonon`)  
**Scope:** Classical 1D dimensionless oscillator chains (`k = k_B = 1`). No SI, DFT, or quantum claims.

---

## 1. Previously Published Results (Target)
- Alseiari & Hilke, *Thermal rectification with topological edge states* (arXiv:2312.12374): exact BISL↔SSH mapping (`m_{2n+1}=1/t_2, m_{2n}=1/t_1, E_j = t_1+t_2−ω_j²`), single edge mode at `ω=√(1/m_1+1/m_2)` for even `N`, rectification of O(few %) with larger `|J|` when the cold bath touches the edge-state side.

## 2. Independently Reproduced Results (Phases I–II)
- Eigenvalue mapping exact to `<1e-10`; winding `ν=1` vs `0`; `N=20` edge mode `ω=1.58114=√2.5`, `IPR=0.785`, `ξ≈1.44` (`data/processed/phase1_summary.json`).
- Clean-limit exact mirror-matched `ν=0` control (`triv_mirror`, no pinning): `ΔR = -0.0068 ± 0.012` (`data/processed/phase2_baseline_summary.json`).
- Harmonic reciprocity (`λ_D=0`), equal-T zero current (`1.21e-5 ± 5.1e-5`), linear-response limit (`ΔT→0`), and Langevin FDT (`tests/test_langevin_fdt.py`, 36/36 pytest passing).

## 3. Newly Generated Validation Results

### 3.1 Phase VI — Energy Balance & Timestep Convergence (**PASSED**)
Source: `data/raw/phase6_dt_validation_raw.csv`, `data/processed/phase6_dt_validation.json` (`128` trajectories, `fastmath=False`, `t_equil=t_prod=3e5`, `n_seeds=8`, exact discrete OU thermostat work `J_O_L, J_O_R`).

| `dt` | `topo R_s` | `topo res_O` (F/R) | `primary R_s` | `primary res_O` (F/R) |
|---|---|---|---|---|
| `0.05` | `-0.0022 ± 0.0149` | `+0.05% / -0.03%` | `+0.1824 ± 0.0109` | `+0.02% / +0.01%` |
| `0.025` | `-0.0073 ± 0.0125` | `+0.01% / -0.01%` | `+0.1660 ± 0.0135` | `+0.00% / +0.00%` |
| `0.0125` | `-0.0175 ± 0.0108` | `+0.00% / -0.00%` | `+0.1766 ± 0.0145` | `+0.00% / +0.00%` |
| `0.00625` | `-0.0084 ± 0.0107` | `+0.00% / +0.00%` | `+0.1656 ± 0.0112` | `+0.00% / +0.00%` |

- **Root cause of original 9.80% imbalance:** small-sample noise (`n=4`) in the continuous proxy `J_bath_R = -λ(T_R/m_R - <v_R²>)` where `λT_R/m_R = 0.03 ≫ |J| ≈ 0.0017`. Over `n=12` (Phase VI): `+1.00% (z=-0.12)`; over `n=32` (Phase III `main`): `+4.39% (z=-1.28)`. Exact discrete OU energy balance closes to `≤0.01%` at `dt=0.025`.
- **Root cause of original `z=+3.82` timestep discrepancy:** anomalously tight `n=8` sample variance (`std=3.47e-5` vs true `8.55e-5` at `n=32`). Using true `std`, `ΔJ` was `2.21σ`. Refined `dt` confirms stability.

### 3.2 Phase III — Revalidation & Boundary Audit (**Reproduced; Confound Identified**)
Source: `data/raw/phase3_revalidation_raw.csv`, `data/processed/phase3_revalidation.json` (`dt=0.025`, `n=32/dir`, `t_equil=3e5`, `t_prod=6e5`, `fastmath=False`, 10,000 bootstrap resamples).

- `topo`: `J_F = +2.1190e-3 ± 1.3e-5`, `J_R = -2.1552e-3 ± 1.4e-5`, **`R_s = -0.00847 ± 0.00453`** (`95% CI [-0.01582, -0.00101]`).
- `primary`: `J_F = +2.4311e-3 ± 1.4e-5`, `J_R = -1.7302e-3 ± 1.2e-5`, **`R_s = +0.16844 ± 0.00439`** (`95% CI [+0.16104, +0.17541]`).
- **`ΔR (topo − primary) = -0.17691 ± 0.00513`** (`95% CI [-0.18716, -0.16717]`, `p(<0) = 1.0000`).
- **Critical confound from boundary audit:** `primary` matches `ω (1.5811), IPR (0.7858 vs 0.7847), ξ (1.427 vs 1.443), p1 (0.8801 vs 0.8824), C1 (0.7500)` to `<1%`, **but** introduces strong pinning (`κ_L=[0.760, 3.211], κ_R=1.0`) and changes `m_R` (`2.0 → 0.5`), cutting boundary on-site nonlinear RMS force from `(23.77, 23.77)` to `(0.97, 1.43)` (~25×).

### 3.3 Phase IV — Four-Normalization Anharmonicity Audit (**Confound Confirmed**)
Source: `data/raw/phase4_norm_audit_raw.csv`, `data/processed/phase4_norm_audit.json` (`dt=0.025`, `n=16/dir`, `320` trajectories).

- `topo` (`onsite R_s = -0.0106 ± 0.0087`) flips to `+0.0086` to `+0.0205` under all 4 bond quartic normalizations (`β_global=3.12, β_boundary=6.14, β_edge=0.16, β_energy=5.58`).
- `primary` (`onsite R_s = +0.1843 ± 0.0068`) **collapses completely** to `-0.0085` to `-0.0246` under all 4 bond quartic normalizations (`β_global=3.09, β_boundary=0.40, β_edge=1.87, β_energy=5.73`).
- **Conclusion:** the `+17–18%` rectification in `primary` originates from asymmetric on-site pinning coupled to `λ_D x_i⁴`, NOT from an intrinsic advantage of a trivial boundary resonance over a topological edge state.

### 3.4 Phase V — Expanded Disorder Study (`N_real = 32/condition`)
Source: `data/raw/phase5_disorder_expanded_raw.csv`, `data/processed/phase5_disorder_expanded.json`, `figures/fig8_disorder_robustness.png` (`8` pilot + `24` new realizations per condition). Ordered baseline: `R_s = -0.08608 ± 0.00899`.

| `σ` | STS `in_win` / `IPR` | Onsite `in_win` / `IPR` | STS `R_s` (95% CI) | Onsite `R_s` (95% CI) | Paired `onsite−STS` (95% CI) |
|---|---|---|---|---|---|
| `0.1` | `1.00 / 0.883` | `0.94 / 0.882` | `-0.0845 [-0.1011,-0.0689]` | `-0.0882 [-0.1042,-0.0725]` | `-0.0037 [-0.0245,+0.0166]` |
| `0.2` | `1.00 / 0.884` | `0.56 / 0.881` | `-0.0594 [-0.0732,-0.0453]` | `-0.0867 [-0.1023,-0.0721]` | `-0.0273 [-0.0503,-0.0058]` |
| `0.4` | `1.00 / 0.885` | `0.22 / 0.854` | `-0.0399 [-0.0631,-0.0185]` | `-0.0395 [-0.0659,-0.0104]` | `+0.0004 [-0.0285,+0.0332]` |
| `0.6` | `1.00 / 0.866` | `0.03 / 0.689` | `-0.0125 [-0.0355,+0.0109]` | `-0.0573 [-0.0914,-0.0247]` | `-0.0447 [-0.0866,-0.0047]` |

- **STS chiral residual:** `max|Γ(D-cI)Γ⁻¹+(D-cI)| = 8.9e-16` across all 128 realizations (`<|Δω²|>=0.0000`).
- **Pilot reversal:** the pilot (`n=8`) `σ=0.4` gap (`-0.053 ± 0.013`) **vanished** at `N_real=32` (`+0.0004 ± 0.0161`).
- **Key decoupling:** chiral symmetry rigorously protects **linear edge-mode localization and spectral pinning**, but does **not** protect **nonlinear thermal rectification**.

## 4. Passed vs Unresolved
- **Passed:** Phase I, II, VI (`dt` + exact energy balance), III (numerical convergence), IV (4-norm invariance), V (`N_real=32`), pytest (`36/36`).
- **Resolved as confound (not topology advantage/disadvantage):** Phase III `ΔR = -0.177` (explained by pinning + `λ_D x⁴` asymmetry + `m_R`).
- **Not supported:** Hypothesis H3 (that chiral protection of the edge mode automatically protects thermal rectification).

## 5. Limitations & Next Experiments
- Classical 1D dimensionless chains only; no quantum statistics or material parameters.
- Open follow-up: construct a pinning-free trivial boundary-resonance control with matched `F_rms` at both boundaries, and repeat Phase V with bond anharmonicity (where on-site `λ_D x⁴` does not itself break chiral symmetry).
