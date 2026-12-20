# Phase I + Phase II results (executed, verified)

All numbers below come from the scripts in `experiments/` and the raw files in
`data/processed/` / `data/raw/`. Dimensionless units (k = kB = 1).

## Phase I — harmonic BISL and SSH mapping

- BISL nonzero eigenvalues map to SSH eigenvalues via `E = t1 + t2 - w^2` to < 1e-10
  (`tests/test_bisl_ssh_mapping.py`, 16 tests).
- Winding number from the Bloch trajectory matches the analytic value:
  - m1=0.5, m2=2 (t2>t1): ν = +1.
  - m1=2, m2=0.5 (t1>t2): ν = 0.
- Bulk gap in ω²: (1.0, 4.0) for both mass orders.
- Edge states (N=20 -> 19 strain sites, odd):
  - topological (ν=1): one mode at ω = 1.58114 = √2.5, IPR = 0.785, ξ ≈ 1.44, 99.6% left weight.
  - trivial (ν=0): one mode on the right, identical ω, IPR, ξ (mirror image).
- N=21: topological -> 2 hybridized edge modes; trivial -> 0.
- Figures: `figures/fig1_band_structure.png`, `fig2_edge_localization.png`,
  `fig3_winding.png`. Data: `data/processed/phase1_summary.json`,
  `phase1_eigenfrequencies.csv`.

Important subtlety verified: for N=20 (odd number of strain sites) the finite chain
**always** has one zero-energy boundary state — on the left if m1<m2 (ν=1), on the
right if m1>m2 (ν=0). The paper states exactly this for the N=20 rectification section.
Only N=21 (even strain sites) has 2 or 0 edge states.

## Phase II — NEMD baseline (N=20, T_H=1.5, T_C=0.5, λ=0.01, λ_D=0.1, dt=0.05)

8 independent seeds, 2e7 equilibration + 1.2e7 production steps per trajectory
(`data/processed/phase2_baseline_summary.json`):

| system | J_F (×1e-3) | J_R (×1e-3) | R_s | R |
|---|---|---|---|---|
| topological (m1=0.5,m2=2) | +2.1315 ± 0.0002 | −2.1817 ± 0.0002 | −0.0116 ± 0.0074 | 0.012 |
| trivial (m1=2,m2=0.5) | +2.2024 ± 0.0003 | −2.1229 ± 0.0003 | +0.0184 ± 0.0095 | 0.018 |

- R is O(1–2%), "a few percent" as reported in the paper.
- Topological sign matches the paper: |J| larger when the cold reservoir is on the
  edge-state side (R_s < 0). The trivial chain is the mirror image and flips the sign.
- **Exact mirror match**: |J_F(top) | ≈ |J_R(triv)| and |J_R(top)| ≈ |J_F(triv)|
  within ~1% -> the trivial (ν=0) system is a perfectly matched boundary-resonance
  control. Clean-limit ΔR = R_topo − R_triv = −0.0068 ± 0.012 -> **consistent with 0**.
  No independent clean-limit topological contribution beyond the boundary state.

### λ_D sweep (3 seeds; `figures/fig4_rectification_vs_lambdaD.png`, `phase2_lambdaD_sweep.json`)

| λ_D | R_s (topological) | R_s (trivial) |
|---|---|---|
| 0.00 | +0.0010 ± 0.0131 | +0.0011 ± 0.0131 |
| 0.05 | −0.0464 ± 0.0155 | +0.0381 ± 0.0105 |
| 0.10 | −0.0013 ± 0.0149 | +0.0278 ± 0.0095 |
| 0.20 | +0.0124 ± 0.0188 | +0.0196 ± 0.0260 |
| 0.40 | −0.0528 ± 0.0138 | +0.0283 ± 0.0260 |

- Harmonic limit λ_D=0: R = 0 within error (reciprocity ✓).
- Anharmonic: |R| ~ 1–5%; G_avg decreases monotonically with λ_D (2.48e-3 -> 1.25e-3).
- The monotonic *growth* of R with λ_D is within our noise (SE ~1.5–2.5% per point);
  we do not over-claim it.

### Validation (`data/processed/phase2_validation.json`)

- Timestep: J(dt=0.05) = 2.153e-3 ± 7.6e-5 vs J(dt=0.025) = 2.233e-3 ± 1.2e-4
  -> converged within error.
- Equal temperature (T_L=T_R=1): J = 1.21e-5 ± 5.1e-5 -> zero within error.
- Linear response: R_s(ΔT=1.0) = −0.0269 ± 0.0141; R_s(ΔT=0.4, 10 seeds) =
  −0.0066 ± 0.0317 -> consistent with R→0 as ΔT→0.
- FDT/equilibrium: harmonic chain at T=1 equilibrates to mean T = 0.985 (test tolerance
  0.15/site, 0.06/mean); force-free OU gives T = 0.991/0.989. `tests/test_langevin_fdt.py`.
