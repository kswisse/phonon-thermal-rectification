# RESEARCH_AUDIT.md (living draft — Phase I + II complete; III–VI pending)

This audit separates what is established from primary literature, what was reproduced,
what is newly generated, and what remains. Computational study only — no experimental
validation is claimed.

## A. Literature-supported facts

- Alseiari & Hilke, arXiv:2312.12374 (verified against the fetched full text):
  BISL maps exactly onto SSH with `m_{2n+1}=1/t2`, `m_{2n}=1/t1`, `H_s = H_SSH − (t1+t2)I`,
  `E_j = t1+t2−ω_j²`; single edge state at `ω=√(1/m1+1/m2)` for N even, t1<t2.
- Rectification requires nonlinearity + asymmetry; reported magnitude is "a few percent".
  Paper's convention: larger |J| when the cold reservoir is on the edge-state side.
- Terraneo et al. 2002, Jiang et al. 2010, Ren et al. 2022, Su et al. 2026 exist as cited in
  the proposal; only Alseiari & Hilke was used as the quantitative reproduction target here.

## B. Successfully reproduced published results (Phase I + II)

- BISL→SSH eigenvalue mapping exact to <1e-10; winding number ν=1 vs 0; edge states in
  the topological phase, none in the N=21 trivial chain.
- N=20 NEMD: |R| ≈ 1–2% the right order; sign matches the paper (cold-on-edge gives
  larger current); harmonic limit R=0; equal-T zero current; timestep convergence.
- Exact mirror control: the ν=0 mass-inverted chain has an identical boundary state and
  reproduces the same |R|.

## C. Independently generated numerical results

- Quantitative edge diagnostics: ω=1.58114=√2.5, IPR=0.785, ξ≈1.44.
- Clean-limit paired comparison: ΔR = R_topo − R_triv = −0.0068 ± 0.012 (consistent with 0).
- λ_D sweep (3 seeds): |R| up to ~5%, G_avg decreasing 2.48e-3→1.25e-3.
- Validation numbers (timestep, equal-T, linear response, FDT).

## D. Hypotheses supported by evidence

- **H1 (reproduction)**: supported — mapping, edge states, qualitative rectification and
  sign reproduced.
- **H2 (trivial resonance reproduces clean-limit rectification)**: supported in the clean
  limit by the exact mirror-matched ν=0 control (ΔR consistent with 0).

## E. Hypotheses rejected or unresolved

- **H3 (topological robustness advantage under symmetry-preserving disorder)**: **unresolved**
  — Phase V not yet run. Clean-limit ΔR is zero, so the only plausible place for an
  advantage is under perturbations that distinguish the two boundary states.
- **H4 (bond anharmonicity changes magnitude/range)**: **unresolved** — Phase IV not run.

## F. Numerical and physical limitations

- Classical 1D dimensionless model; no quantum/Bose-Einstein statistics, no real material
  constants, no 3D/multi-branch physics. No room-temperature claim.
- Statistics: R_s per point has SE ~1.5–2.5% (3 seeds); the λ_D *growth trend* is within
  noise. Paper used ~100 configs × 2e10... (100 × 2e5 steps over ~10^7 time); our budget
  is smaller. Full block/autocorrelation/bootstrap analysis (Phase VI) is partial (block SE
  and seed-based SE only).
- Mirror control is exact only because of the odd-site termination; a defect-based
  trivial control (added boundary mass/spring) has not yet been built.

## G. Potential novelty

- The controlled statement that a ν=0 boundary state matched by symmetry reproduces the
  clean-limit rectification (ΔR=0) is a useful negative baseline. Any topological claim
  must come from Phase V (disorder), not from the clean limit.

## H. Remaining work before manuscript submission

1. Phase III: defect-based trivial boundary control + explicit mode-matching optimization
   (frequency, ξ, IPR, contact weight), residual mismatch table, paired NEMD.
2. Phase IV: bond cubic-quartic anharmonicity with justified normalization; compare with
   on-site quartic.
3. Phase V: symmetry-preserving vs symmetry-breaking disorder; real-space topological
   diagnostic; paired realizations; strength sweep.
4. Phase VI: block averaging / autocorrelation / bootstrap CIs for ΔR; more seeds to
   resolve the λ_D trend.
5. Figures 5–9 and final report sections; retraction and citation checks.
