# Phonon Topological Rectification

Computational (classical NEMD) study of whether bulk phonon topology contributes
independently to nonlinear thermal rectification beyond a matched boundary-localized
resonance (primary reproduction target: Alseiari & Hilke, arXiv:2312.12374).

## Status (validated milestone)

| Phase | Status | Key validated output |
|---|---|---|
| I — BISL/SSH reconstruction | **done, verified** | `phase1_summary.json`, `fig1`–`fig3` |
| II — NEMD baseline reproduction | **done, validated** | `phase2_baseline_summary.json`, `fig4` |
| III — Trivial control + paired NEMD | **done, revalidated (`dt=0.025`, `n=32/dir`)** | `phase3_revalidation.json`, `fig5`–`fig6` |
| IV — On-site vs bond anharmonicity | **done, 4-norm audited (`dt=0.025`, `n=16/dir`)** | `phase4_norm_audit.json`, `fig7` |
| V — Symmetry-classified disorder | **done, expanded (`N_real=32/cond`)** | `phase5_disorder_expanded.json`, `fig8_disorder_robustness.png` |
| VI — Convergence & statistics | **PASSED (`dt=0.05..0.00625`, exact OU work)** | `phase6_dt_validation.json`, `convergence_report.md`, `fig9` |

See [SCIENTIFIC_VALIDATION_REPORT.md](SCIENTIFIC_VALIDATION_REPORT.md) for the complete
validation audit, confounds discovered, and scientific conclusions.

## Verification & Deliverables

- `python -m pytest -q` → **36 passed**
- Root deliverables: `results_summary.csv` (54 rows), `simulation_log.csv` (120 rows),
  `parameter_registry.json`, `convergence_report.md`, `SCIENTIFIC_VALIDATION_REPORT.md`,
  `RESEARCH_AUDIT.md`, `reproducibility.md`, `EXECUTION_LOG.md`.
- Figures: `figures/fig1`–`fig9` (including `fig8_disorder_robustness.png`).
- All original pilot datasets are preserved unmodified; validated reruns are stored under
  `*_validation*`, `*_revalidation*`, `*_norm_audit*`, and `*_expanded*`.

All quantities are dimensionless (`k = k_B = 1`). No SI or room-temperature claim is made.
