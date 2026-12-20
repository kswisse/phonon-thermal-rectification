# MASTERPLAN — Topology Versus Boundary Resonance in Nonlinear Phonon Thermal Rectification

Status: living document. Every deviation from the original proposal is recorded in §7 (Audit).

---

## 1. Research question

Does **bulk phonon topology** provide an independent contribution to nonlinear thermal
rectification beyond (a) ordinary boundary-localized resonances, (b) structural asymmetry,
(c) anharmonicity, and (d) reservoir coupling?

Primary hypothesis under test: **H3** — if topology confers an advantage, it appears under
perturbations that preserve the protecting (chiral) symmetry and the bulk gap, and
vanishes/changes when that symmetry is broken. H1, H2, H4 are stated in the proposal.

## 2. Primary reproduction target

Alseiari & Hilke, *Thermal rectification with topological edge states*, arXiv:2312.12374 (2023).
Verified against the fetched full text (`research/notes/thermal-rectification-with-topological-edge-states.md`).

## 3. Verified model (exact conventions taken from the paper)

### 3.1 Harmonic BISL
1D chain, N masses, alternating `m_odd = m₁`, `m_even = m₂`, nearest-neighbour springs `k = 1`.

- Kinetic energy: **standard ½ m ẋ²** (paper Eq. 1 prints `ẋ²/(2m)`, a misprint — contradicted by
  its EOM `ẍₙ = −(1/mₙ)∂H/∂xₙ` and its temperature definition `Tₙ = mₙ⟨ẋₙ²⟩`; see Audit D1).
- Dynamical matrix (paper Eq. 3): `Hₘ = −M⁻¹K`, `Hₘ x = ẍ`, eigenvalues `−ω²`.
  Equivalent mass-weighted form used here: `D = M^(-1/2) K M^(-1/2)`, `D u = ω² u`, `x = M^(-1/2) u`.
- Strain matrix `H_s` (paper Eq. 6), size (N−1)×(N−1): diag `−(1/mₙ + 1/mₙ₊₁)`,
  off-diagonal `1/mₙ₊₁`. Eigenvalues = `−ω²` for the N−1 nonzero modes.

### 3.2 BISL ↔ SSH mapping (paper Eqs. 4–7)
```
m_{2n+1} = 1/t₂ = m₁        m_{2n} = 1/t₁ = m₂
t₁ = 1/m₂                   t₂ = 1/m₁
H_s = H_SSH − (t₁ + t₂) I
E_j = t₁ + t₂ − ω_j²
```
`H_SSH` is the (N−1)-site SSH chain with zero diagonal and alternating hoppings
`t₁, t₂, t₁, …` (leftmost = t₁). Verified: `H_s + (t₁+t₂)I` has zero diagonal and
off-diagonals `1/mₙ₊₁ ∈ {t₁, t₂}`. ✓

### 3.3 Topology
Bloch SSH: `H(k)=[[0, q(k)],[q(k)*,0]]`, `q(k)=t₁+t₂ e^(−ika)`.
Winding number `ν = 1` if `|t₂|>|t₁|`, else 0 (with the paper's unit-cell convention).
Edge state (single, N even, t₁<t₂) at `E=0` ⇔ `ω_edge = √(t₁+t₂) = √(1/m₁+1/m₂)`.
- N even (N−1 odd sites): one edge state.
- N odd (N−1 even sites): two edge states at `E ≈ ±t₂(t₁/t₂)^((N−1)/2)(1−t₁²/t₂²)`.

### 3.4 Anharmonicity (paper)
On-site quartic: `V = λ_D Σ xₙ⁴`, force `−4 λ_D xₙ³`. `λ_D = 0.1` in the rectification figure.

### 3.5 Langevin reservoirs (paper Eq. 11)
**Exact paper form** (this is the one used; see Audit D2):
```
mₙ ẍₙ = −∂U/∂xₙ − λₙ ẋₙ + √(2 λₙ Tₙ) ξₙ(t),   ⟨ξₙ(t)ξₘ(t')⟩ = δₙₘ δ(t−t')
```
`λₙ = λ` only on the two end masses, 0 in the interior; `λ = 0.01`.
Equivalently per unit mass: `ẍₙ = Fₙ/mₙ − (λ/mₙ)ẋₙ + (√(2λTₙ)/mₙ) ξₙ`.
Temperature: `Tₙ = mₙ⟨ẋₙ²⟩` (kB=1).

### 3.6 Heat current (paper Eq. 14, generalised to bond potentials)
```
J_{n+1/2} = −½ ⟨(ẋₙ + ẋₙ₊₁) V'_n(rₙ)⟩,   rₙ = xₙ₊₁ − xₙ
```
For the harmonic bond (k=1): `V' = rₙ`. Independent estimate from reservoir energy exchange
must balance this in steady state.

### 3.7 Rectification metrics
Raw signed currents reported always. Signed coefficient `R_s = (J_F − J_R)/(J_F + J_R)`,
`R = |R_s|`, `G_F = J_F/ΔT`, `G_R = J_R/ΔT`, `G_avg = (J_F+J_R)/(2ΔT)`.
(Paper's Fig. 4 caption formula is garbled — Audit D4. We use the standard signed R_s and
report `2 R_s` if a direct comparison to their "relative rectification" is needed.)

### 3.8 Reference parameters
| quantity | value |
|---|---|
| N (rectification) | 20 (single edge state) |
| N (edge spectrum) | 21 |
| m₁, m₂ (topological) | 0.5, 2.0 |
| m₁, m₂ (trivial) | 2.0, 0.5 |
| λ (bath) | 0.01 |
| λ_D (on-site quartic) | 0.1 |
| T_L, T_R | 1.5, 0.5 (ΔT=1, T̄=1) |
| dt | 0.05 |
| k, k_B | 1 |

## 4. Computational architecture

```
phonon-topological-rectification/
  src/models/        bisl.py, ssh.py, dynamical_matrix.py
  src/topology/      winding_number.py, edge_modes.py, localization.py
  src/dynamics/      langevin.py, integrators.py, nemd.py
  src/transport/     heat_current.py, rectification.py
  src/controls/      trivial_boundary.py, mode_matching.py, disorder.py
  src/analysis/      statistics.py, convergence.py, plotting.py
  tests/
  experiments/01..06
  data/raw, data/processed, figures/, reports/
```
Integrator: **BAOAB** (Langevin splitting) in `numba` njit for the hot loop. Justification:
dt·ω_max ≈ 0.07 ≪ 1; BAOAB is 2nd-order accurate for configurational sampling with white noise.

## 5. Verification gates (must pass before interpreting transport)

G1. BISL nonzero ω² (excluding the translation ω²=0) map to SSH eigenvalues `E=t₁+t₂−ω²` within 1e-10.
G2. Edge-state count/location matches analytic prediction (N even→1, N odd→2; trivial→0).
G3. Winding number matches analytic value.
G4. Harmonic, equal-temperature, symmetric system: `R=0` within noise (reciprocity).
G5. `lim_{ΔT→0} R = 0` (linear-response check).
G6. Steady state reached (temperature drift < tolerance); heat current uniform in interior;
     reservoir energy balance closes.
G7. Timestep halving changes J by < statistical error.

## 6. Phases

- **Phase I** — BISL/SSH reconstruction + mapping cross-validation + topology diagnostics. *(foundation)*
- **Phase II** — NEMD baseline: reproduce qualitative rectification (R of order a few %, growing with λ_D) for N=20.
- **Phase III** — Novelty: topological edge state vs **mode-matched trivial boundary resonance**; ΔR = R_topo − R_triv with CIs.
- **Phase IV** — On-site vs bond (cubic-quartic) anharmonicity.
- **Phase V** — Symmetry-preserving vs symmetry-breaking disorder; real-space topological diagnostic.
- **Phase VI** — Statistical validation (block averaging, autocorrelation, bootstrap CIs).

## 7. Audit of proposal vs primary source (and methodology changes)

- **D1 — kinetic-energy misprint.** Paper Eq. 1 writes `ẋ²/(2m)`; the EOM (Eq. 2) and temperature
  (Eq. 13) require `½ m ẋ²`. We implement `½ m ẋ²`. Consequence: none for the spectrum
  (D depends only on K, M) but essential for the dynamics/temperature.
- **D2 — Langevin scaling.** Proposal Eq. 17 uses unscaled `−γẋ + √(2γ k_B T)η`. The paper uses
  mass-scaled `−λẋ` inside `m ẍ = …`, i.e. friction `λ/m`. With unequal boundary masses these
  differ. **We follow the paper** (`m ẍ = −V' − λẋ + √(2λT)ξ`) to reproduce it. The proposal's
  form is retained only as a documented alternative for the control study.
- **D3 — on-site coefficient.** `V=λ_D x⁴` ⇒ force `−4λ_D x³` (factor 4, not ¼βx⁴). Implemented.
- **D4 — rectification formula.** Paper Fig. 4 caption is internally inconsistent; we use the
  standard `R_s` and always report raw `J_F, J_R`.
- **D5 — units.** All quantities dimensionless (k=k_B=1, masses O(1)). No SI / room-temperature
  claim is made anywhere.
- **D6 — computational budget.** Paper averages over 100 configs × 2×10⁵ steps with T~10⁶
  (≈2×10⁹ steps). We run a validated subset (fewer configs, documented block averaging) and
  report the reduced statistics honestly; we do not claim paper-grade precision.

## 8. Acceptance criteria (per phase)

Phase I: G1–G3 pass; edge modes localized (IPR, ξ) and only in the topological phase.
Phase II: qualitative reproduction — R grows with λ_D, small (few %) in magnitude, correct sign
switch when m₁↔m₂; G4–G7 pass.
Phase III: ΔR reported with CI; residual spectral mismatch quantified; conclusion conditional on it.
