# RESEARCH_AUDIT.md (Post-Validation Audit — Phases I–VI Complete)

Computational study only — no experimental validation is claimed. All quantities are
dimensionless (`k = k_B = 1`).

## A. Literature-supported facts

- Alseiari & Hilke, arXiv:2312.12374: BISL maps exactly onto SSH (`m_{2n+1}=1/t_2`,
  `m_{2n}=1/t_1`, `H_s = H_SSH − (t_1+t_2)I`, `E_j = t_1+t_2−ω_j²`); single edge mode
  at `ω = √(1/m_1+1/m_2)` for `N` even, `t_1 < t_2`.
- Rectification requires nonlinearity and asymmetry; reported magnitude is O(few %).

## B. Reproduced published results (Phase I–II)

- BISL→SSH eigenvalue mapping exact to `<1e-10`; winding `ν=1` vs `0`.
- `N=20` topological edge mode: `ω=1.58114=√2.5`, `IPR=0.785`, `ξ≈1.44`, 99.6% left weight.
- Baseline NEMD (`N=20, λ=0.01, λ_D=0.1, T_H=1.5, T_C=0.5`): `R_s = -0.0085 ± 0.0045`
  (revalidated `dt=0.025`), matching sign (larger `|J|` when cold bath is on the edge-mode side).
- Clean-limit exact mirror control (`triv_mirror`, `ν=0`, no pinning): `ΔR ≈ 0`.

## C. Validated independent findings (Phases III–VI)

1. **Phase VI convergence PASSED** (`data/processed/phase6_dt_validation.json`):
   - Exact discrete OU work residual `res_O = (J_O_L - J_O_R - dE/dt)/|J|` is `≤0.05%` (`dt=0.05`),
     `≤0.01%` (`dt=0.025`), and `0.00%` (`dt=0.0125, 0.00625`).
   - The original 9.80% `primary rev` bath imbalance was pure small-sample noise (`n=4`) in
     the continuous proxy `J_bath_R`. Over `n=32`, `z=-1.28`.
   - The original `z=+3.82` timestep flag on `primary fwd` came from an anomalously tight
     `n=8` variance (`std=3.47e-5` vs true `8.55e-5`). At `dt=0.025..0.00625`, `primary R_s`
     is stable (`+0.1660 → +0.1766 → +0.1656`).
2. **Phase III revalidated — and confound identified** (`data/processed/phase3_revalidation.json`):
   - `topo R_s = -0.00847 ± 0.00453` (`95% CI [-0.01582, -0.00101]`)
   - `primary R_s = +0.16844 ± 0.00439` (`95% CI [+0.16104, +0.17541]`)
   - `ΔR = -0.17691 ± 0.00513` (`95% CI [-0.18716, -0.16717]`, `p(<0)=1.0000`).
   - **Boundary audit**: although `ω, IPR, ξ, p1, C1` match `<1%`, `primary` introduces strong
     pinning (`κ_L=[0.760, 3.211], κ_R=1.0`) and changes `m_R` from `2.0` to `0.5`, slashing
     boundary on-site nonlinear RMS force from `(23.77, 23.77)` to `(0.97, 1.43)`.
3. **Phase IV 4-normalization audit confirms confound** (`data/processed/phase4_norm_audit.json`):
   - Under ALL 4 bond normalizations (`β_global=3.09`, `β_boundary=0.40`, `β_edge=1.87`,
     `β_energy=5.73`), `primary` collapses from `+0.1843 ± 0.0068` (`onsite`) to `-0.0085..-0.0246`.
   - `topo` flips from `-0.0106` (`onsite`) to `+0.0086..+0.0205` under all bond normalizations.
   - Therefore, the `+17–18%` rectification in `primary` is driven by the asymmetric on-site
     pinning interacting with `λ_D x^4`, NOT by trivial-resonance superiority.
4. **Phase V expanded disorder study (`N_real=32/cond`)** (`data/processed/phase5_disorder_expanded.json`):
   - **Localization robustness IS protected by chiral symmetry**: STS keeps `max|chiral|=8.9e-16`,
     `<|Δω²|>=0.0000`, `in_window=1.00` for all `σ∈[0.1, 0.6]`; onsite collapses to `in_window=0.03`.
   - **Rectification robustness is NOT protected by chiral symmetry**: the pilot `n=8` gap at
     `σ=0.4` vanished at `N_real=32` (`+0.0004 ± 0.0161`). STS decays monotonically to `-0.0125 ± 0.0120`
     at `σ=0.6`, whereas chiral-breaking onsite retains `-0.0573 ± 0.0175`.

## D. Hypothesis scorecard

- **H1 (reproduction)**: **Supported.**
- **H2 (trivial resonance reproduces clean-limit rectification)**: **Supported** by the exact mirror-matched `ν=0` control (`ΔR ≈ 0`).
- **H3 (chiral symmetry protection confers rectification robustness)**: **Not supported** at `N_real=32` — linear spectral/localization robustness is decoupled from nonlinear thermal rectification robustness.
- **H4 (bond anharmonicity alters rectification)**: **Supported** — removes the pinning-amplified rectification in `primary` and flips the sign of `topo` `R_s` under all 4 normalizations.

## E. Remaining limitations

- Classical 1D dimensionless oscillator chains; no quantum/Bose-Einstein statistics or real materials.
- Designing a pinning-free, mass-matched trivial defect control that preserves boundary `F_rms`
  without introducing on-site pinning asymmetry remains open future work.
