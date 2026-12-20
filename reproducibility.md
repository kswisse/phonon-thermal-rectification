# Reproducibility

Computational (NEMD) study only — no experimental data are used. All quantities are
dimensionless (`k = k_B = 1`, unit mass scale O(1)); no SI or room-temperature claim is made.

## Environment

- OS: Windows (PowerShell), 16 logical CPUs used as 8-process worker pools.
- Python 3.12.10
- numpy 2.5.1, scipy 1.18.1, matplotlib 3.11.2, pandas 3.0.5, numba 0.68.1, pytest 9.1.1
- Integrator: BAOAB Langevin splitting, numba `@njit(cache=True, fastmath=True)`
  (`src/dynamics/integrators.py`). `numba` caches compiled kernels in `__pycache__`;
  the first trajectory of a session pays ~10 s JIT compile time.

## Model conventions

All conventions were verified against Alseiari & Hilke (arXiv:2312.12374) before coding.
The exact model and the audit of proposal-vs-paper differences (D1–D6) are in
`MASTERPLAN.md`:

- BISL: `m_odd = m1`, `m_even = m2`, nearest-neighbour springs `k_n = 1`, kinetic energy
  `1/2 m xdot^2`, on-site quartic `U = lamD sum x_n^4` (force `-4 lamD x_n^3`).
- Langevin: `m xddot = -V'(r) - lam xdot + sqrt(2 lam T) xi` on the two end masses only,
  `lam = 0.01`, T_L/T_R = 1.5/0.5 at the paper point (`lam_i = 0` in the interior).
- Current: `J_{n+1/2} = -1/2 <(v_n + v_{n+1}) V'_n(r_n)>`, `r_n = x_{n+1} - x_n`,
  `V'_n = k_n r_n + alpha_n r_n^2 + beta_n r_n^3`.
- Rectification metric (`src/transport/rectification.py`): `R_s = (|J_fwd| - |J_rev|) /
  (|J_fwd| + |J_rev|)`, `R = |R_s|`, `G_avg = (|J_fwd| + |J_rev|)/(2 dT)`, where `fwd`
  is hot-left and `rev` is hot-right. The signed forward/reverse currents are always
  reported alongside. `R_s < 0` means the reverse bias (cold reservoir on the left edge)
  carries the larger current magnitude.

## How to rerun

Run from the project root (`C:\Opencode\phonon-topological-rectification`). Tests use
`conftest.py` which adds `src/` to `sys.path`.

```powershell
# unit / model / integrator tests
python -m pytest -q

# Phase I — BISL/SSH mapping + winding + edge modes  (~seconds)
python experiments/01_linear_baseline/run_linear.py

# Phase II — NEMD baseline, lambda_D sweep, validation (~3 min)
python experiments/02_nemd_reproduction/run_baseline.py
python experiments/02_nemd_reproduction/run_lambdaD_sweep.py
python experiments/02_nemd_reproduction/run_validation.py

# Phase III — control construction, mode matching, paired NEMD (~20 min)
python experiments/03_control/explore_controls.py
python experiments/03_control/run_mode_matching.py
python experiments/03_control/run_paired_nemd.py

# Phase IV — on-site vs bond anharmonicity (~10 min)
python experiments/04_anharmonicity/run_bond_anharm.py

# Phase V — symmetry-classified disorder in mechanical SSH (~10 min)
python experiments/05_disorder/run_symmetry_disorder.py

# Phase VI — convergence, block averaging, bootstrap (~2 min)
python experiments/06_validation/run_convergence.py
python experiments/06_validation/build_deliverables.py
```

WARNING: running an experiment script overwrites its outputs in `data/raw/`,
`data/processed/` and `figures/`. All parameters, seeds and conditions are fixed in the
scripts; no external configuration files are needed.

## Data and artefacts

- Raw per-trajectory currents: `data/raw/*.csv` (columns include condition, direction,
  seed, signed block-averaged current, within-trajectory block SE, bath power estimates,
  and model parameters).
- Processed summaries: `data/processed/*.json` (means, standard errors of independent
  seeds, temperature/current profiles, mode diagnostics, metadata).
- Figures: `figures/fig1..fig9_*.png`.
- Required deliverables at project root: `results_summary.csv`, `simulation_log.csv`,
  `parameter_registry.json`, `convergence_report.md`, `reproducibility.md`,
  `RESEARCH_AUDIT.md`, `SCIENTIFIC_VALIDATION_REPORT.md`, `EXECUTION_LOG.md`.

## Validated milestone reruns (non-destructive)

All original pilot outputs are preserved unmodified. The validation milestone added:

```powershell
python experiments/06_validation/validate_phase6_dt.py           # phase6_dt_validation.{csv,json}
python experiments/03_control/revalidate_phase3.py               # phase3_revalidation.{csv,json}
python experiments/04_anharmonicity/audit_phase4_normalization.py # phase4_norm_audit.{csv,json}
python experiments/05_disorder/expand_phase5_disorder.py         # phase5_disorder_expanded.{csv,json}, fig8_disorder_robustness.png
```

## Seeds and determinism

- Each NEMD trajectory is seeded explicitly (`numpy.random.default_rng` for the initial
  thermal velocities, and `np.random.seed(seed)` inside the numba kernel for Langevin
  noise). Re-running a script reproduces the same per-seed currents.
- Error bars on NEMD currents are standard errors of independent trajectory means
  (not block-time estimates). Within-trajectory block SEs (`J_block_se`) are retained in
  the raw CSV as a diagnostic; block averaging of the production window is verified in
  Phase VI (`convergence_report.md`).
- `R_s` uncertainty is propagated from the forward and reverse independent-seed errors by
  `transport/rectification.py` (delta method) and cross-checked by bootstrap resampling in
  Phase VI.
- Windows multiprocessing uses spawn; `ProcessPoolExecutor` workers import the task
  functions from importable modules, and all scripts guard their entry point with
  `if __name__ == "__main__"`.

## Units and scope

The results apply to classical 1D oscillator chains with the stated Hamiltonian; they are
not predictions for room-temperature silicon or SiC devices (proposal §8). No parameter is
fitted to experiment.
