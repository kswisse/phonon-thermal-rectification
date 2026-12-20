# Phonon Topological Rectification

Computational study of whether bulk phonon topology contributes independently to
nonlinear thermal rectification beyond a matched boundary-localized resonance
(Alseiari & Hilke, arXiv:2312.12374).

## Status (this session)

| Phase | Status |
|---|---|
| I — BISL/SSH reconstruction | **done, verified** (18 tests pass) |
| II — NEMD baseline reproduction | **done, validated** (harmonic limit, reciprocity, timestep, linear response) |
| II-b — clean-limit topological vs matched trivial | **preliminary result**: ΔR ≈ 0 (exact mirror-matched control) |
| III — defect-based trivial control + mode matching | pending |
| IV — bond anharmonicity | pending |
| V — disorder robustness | pending |
| VI — full statistical validation | pending |

See `MASTERPLAN.md` (verified model + audit of proposal-vs-paper discrepancies) and
`RESEARCH_AUDIT.md`.

## Layout

```
src/models/      bisl.py, dynamical_matrix.py, ssh.py
src/topology/    winding_number.py, localization.py, edge_modes.py
src/dynamics/    integrators.py (BAOAB, numba), nemd.py
src/transport/   rectification.py
tests/           test_bisl_ssh_mapping.py, test_langevin_fdt.py
experiments/01_linear_baseline/run_linear.py
experiments/02_nemd_reproduction/run_baseline.py
experiments/02_nemd_reproduction/run_lambdaD_sweep.py
experiments/02_nemd_reproduction/run_validation.py
data/{raw,processed}/   raw trajectories/summaries + processed JSON/CSV
figures/         fig1..fig4
reports/         phase1_phase2_results.md, metadata
```

Modules are created only when actually used (no empty stubs).

## Reproduce

Requires Python 3.12, numpy, scipy, numba, matplotlib, pytest.

```bash
# from the project root, with src/ importable (conftest.py adds it for pytest)
python -m pytest -q                                  # 18 tests
python experiments/01_linear_baseline/run_linear.py  # Phase I + fig1-3
python experiments/02_nemd_reproduction/run_baseline.py        # ~170 s
python experiments/02_nemd_reproduction/run_lambdaD_sweep.py   # ~200 s
python experiments/02_nemd_reproduction/run_validation.py      # ~85 s
```

All quantities are dimensionless (k = kB = 1). No SI / room-temperature claim is made.
