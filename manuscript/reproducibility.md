# Reproducibility Guide for the Manuscript

This guide describes how to regenerate the manuscript figures and tables from the saved Phase I–VI outputs. It does not require new simulations.

## 1. Repository state

- Project root: `C:\anti\phonon`
- Pre-manuscript Git checkpoint: `bc7435a` (`checkpoint: validated Phases I-VI state before manuscript`)
- Earlier pre-validation checkpoint: `6670a85`
- All quantities are dimensionless ($k_{\mathrm{B}} = k = 1$).

The source code and all original data are preserved. The manuscript build script reads files under `data/processed/` and `data/raw/` and writes only under `manuscript/`.

## 2. Environment

The validated environment recorded in the repository is:

- Windows 10/11, Git Bash or PowerShell
- Python 3.12.10
- numpy 2.5.1, scipy 1.18.1, matplotlib 3.11.2, pandas 3.0.5, numba 0.68.1, pytest 9.1.1
- 8 process workers on a 16-logical-CPU machine for the original simulations

The manuscript assets need only numpy, pandas, and matplotlib. Exact rendering can vary slightly with matplotlib and font versions.

## 3. Rebuild the manuscript assets

From the project root:

```bash
python experiments/06_validation/build_manuscript_assets.py
```

This writes:

- `manuscript/figures/fig1_model_topology.{png,pdf}`
- `manuscript/figures/fig2_phase2_baseline.{png,pdf}`
- `manuscript/figures/fig3_phase3_control_audit.{png,pdf}`
- `manuscript/figures/fig4_phase4_normalization.{png,pdf}`
- `manuscript/figures/fig5_phase5_disorder.{png,pdf}`
- `manuscript/figures/fig6_phase6_convergence.{png,pdf}`
- `manuscript/tables/table1_protocols.{csv,md}`
- `manuscript/tables/table2_topology_diagnostics.{csv,md}`
- `manuscript/tables/table3_phase2_baseline.{csv,md}`
- `manuscript/tables/table3b_phase2_mirror_contrasts.{csv,md}`
- `manuscript/tables/table4_phase2_lambdaD_sweep.{csv,md}`
- `manuscript/tables/table5_phase3_transport.{csv,md}`
- `manuscript/tables/table6_phase3_mode_audit.{csv,md}`
- `manuscript/tables/table7_phase4_norm_audit.{csv,md}`
- `manuscript/tables/table8_phase5_disorder.{csv,md}`
- `manuscript/tables/table8b_phase5_paired.{csv,md}`
- `manuscript/tables/table9_phase6_dt.{csv,md}`
- `manuscript/tables/table10_validation_checks.{csv,md}`

The script contains no random number generation and no simulation calls. Figures are saved at 300 dpi as PNG and as vector PDF.

## 3b. Build the manuscript PDF

`manuscript/manuscript.pdf` is built from `manuscript/manuscript.md` with Pandoc and XeLaTeX:

```bash
python manuscript/build_pdf.py
```

The build runs from the `manuscript/` directory so that the image links in the Markdown source resolve to the PNG files in `manuscript/figures/`. The build needs `pandoc` and `xelatex` (for example, TinyTeX installed with `quarto install tinytex`). The file `manuscript/pdf_header.tex` sets the running header and footer. The file `manuscript/pdf_layout.lua` centers the title block on the first page, prevents duplicate figure captions, keeps Table 1 on a normal portrait page with compact columns, and keeps Table 4 on one page with its caption. The build does not run simulations or change any data.

## 4. Inputs used by the manuscript

Processed summaries:

- `data/processed/phase1_summary.json`
- `data/processed/phase2_baseline_summary.json`
- `data/processed/phase2_lambdaD_sweep.json`
- `data/processed/phase2_validation.json`
- `data/processed/phase3_mode_matching.json`
- `data/processed/phase3_paired_nemd.json`
- `data/processed/phase3_revalidation.json`
- `data/processed/phase4_bond_anharm.json`
- `data/processed/phase4_norm_audit.json`
- `data/processed/phase5_disorder.json`
- `data/processed/phase5_disorder_expanded.json`
- `data/processed/phase6_convergence.json`
- `data/processed/phase6_dt_validation.json`

Raw per-trajectory inputs:

- `data/raw/phase2_baseline_raw.csv`
- `data/raw/phase2_lambdaD_sweep.csv`
- `data/raw/phase3_paired_nemd_raw.csv`
- `data/raw/phase3_revalidation_raw.csv`
- `data/raw/phase4_norm_audit_raw.csv`
- `data/raw/phase5_disorder_expanded_raw.csv`
- `data/raw/phase6_dt_validation_raw.csv`

## 5. Optional: rerun validation scripts

The validated milestone scripts can be rerun, but they overwrite their own outputs. Preserve a checkpoint or copy the outputs first.

```bash
# unit and model tests (existing suite)
python -m pytest -q

# Phase VI exact-work timestep validation
python experiments/06_validation/validate_phase6_dt.py

# Phase III revalidation and boundary audit
python experiments/03_control/revalidate_phase3.py

# Phase IV four-normalization audit
python experiments/04_anharmonicity/audit_phase4_normalization.py

# Phase V expansion to 32 realizations and figure
python experiments/05_disorder/expand_phase5_disorder.py
```

The original production scripts are listed in the root `reproducibility.md`. They are not needed to rebuild the manuscript.

## 6. Numerical conventions

- BAOAB Langevin splitting; production kernels use `fastmath=True`, validation kernels use `fastmath=False`.
- Exact discrete thermostat work in Phase III revalidation and Phase VI: $\Delta E_{\mathrm{bath}} = \frac{m}{2}\left[(v_{\mathrm{after}})^2 - (v_{\mathrm{before}})^2\right]$.
- Current: $J_{n+1/2} = -\frac{1}{2}\langle (v_n + v_{n+1}) V'_n(r_n)\rangle$.
- Signed rectification: $R_{\mathrm{s}} = (\lvert J_{\mathrm{F}}\rvert - \lvert J_{\mathrm{R}}\rvert)/(\lvert J_{\mathrm{F}}\rvert + \lvert J_{\mathrm{R}}\rvert)$.
- Mirror null: $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv,mirror}} = 0$, because mirror symmetry reverses the sign.
- Phase II uncertainty: delta method on independent forward/reverse currents; paired mirror contrast uses raw seeds.
- Phase III uncertainty: paired bootstrap over seed indices, 10,000 resamples.
- Phase V uncertainty: 5,000 bootstrap resamples over 32 disorder realizations; `p_less_zero` is a fraction of negative paired differences, not a p-value.

## 7. Determinism notes

Each simulation trajectory uses explicit seeds for initial velocities and Langevin noise. The processed outputs and raw CSV files are the authoritative record for this manuscript. The manuscript build script is deterministic given those files and the plotting library versions.
