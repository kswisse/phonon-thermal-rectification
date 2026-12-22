# Typesetting and Notation Audit

**Scope.** `manuscript/manuscript.md`, `manuscript/tables/*.md`, `manuscript/figures/*`, `manuscript/references.bib`, `manuscript/pdf_header.tex`, `manuscript/pdf_layout.lua`, `manuscript/build_pdf.py`, `experiments/06_validation/build_manuscript_assets.py`, `manuscript/reproducibility.md`, and `manuscript/publication_readiness_checklist.md`.

**No scientific data were changed.** No simulation was run. `data/` and the root `figures/` folder are unchanged (`git diff 2aa7dc7 -- data figures` is empty). The CSV table files are unchanged; only their Markdown presentation files were regenerated.

## Summary of changes

- 516 mathematical/notation code spans converted to inline math; 36 genuine code/file-path spans retained as monospace.
- All 12 Markdown tables regenerated with mathematical headers and cells; zero raw `_` or `^` outside math mode.
- All 6 figures rebuilt (PNG + PDF) with serif text and serif math (`DejaVu Serif`, `dejavuserif`), and normalized labels.
- 19 display equations numbered (1)–(19); key cross-references added to Eq. (3) and Eq. (11).
- Manuscript PDF rebuilt with Pandoc + XeLaTeX: 19 pages, all A4 portrait, 6 embedded PNGs, no LaTeX errors or warnings. The title block is centered and Table 1 fits on a normal portrait page.

## Blocker items

### B1. Raw `_` and `^` in inline code spans

**Files/locations:** `manuscript/manuscript.md` lines 46–393 (516 spans), for example lines 46, 52, 60, 76, 172, 266, 291, 300.

**Before:** `` `k_B = 1` ``, `` `λ_D=0.1` ``, `` `T_L = 1.5` ``, `` `ω^2 = 2.5` ``, `` `R_s = -0.0116 ± 0.0074` ``, `` `dt = 0.05` ``.

**After:** $k_{\mathrm{B}} = 1$, $\lambda_{\mathrm{D}} = 0.1$, $T_{\mathrm{L}} = 1.5$, $\omega^{2} = 2.5$, $R_{\mathrm{s}} = -0.0116 \pm 0.0074$, $\Delta t = 0.05$.

**Rule applied:** descriptive subscripts upright (`\mathrm{D}`, `\mathrm{L}`, `\mathrm{R}`, `\mathrm{s}`, `\mathrm{avg}`, `\mathrm{rms}`, `\mathrm{B}`, `\mathrm{ref}`, `\mathrm{F}`, `\mathrm{R}`, `\mathrm{O}`, `\mathrm{prod}`, `\mathrm{steps}`, `\mathrm{real}`, `\mathrm{odd}`, `\mathrm{even}`, `\mathrm{edge}`, `\mathrm{max}`, `\mathrm{lo}`, `\mathrm{hi}`, `\mathrm{SSH}`, `\mathrm{s}`, `\mathrm{IPR}`, `\mathrm{SE}`); running indices stay italic ($m_n$, $x_n$, $\omega_j$, $t_1$, $t_2$).

### B2. Raw Markdown table headers and cells

**Files/locations:** `manuscript/tables/table1_protocols.md` through `table10_validation_checks.md`; generator `experiments/06_validation/build_manuscript_assets.py` lines 72–300.

**Before:** headers `nu_analytic`, `n_edge`, `omega2`, `J_forward`, `se_R_s`, `bond_global`, `delta_omega2_abs_mean`; values `2.105e-05`, `inf`, `N20_topo`.

**After:** headers $\nu_{\mathrm{analytic}}$, $n_{\mathrm{edge}}$, $\omega^2$, $J_{\mathrm{F}}$, $\mathrm{SE}(R_{\mathrm{s}})$, $\beta$, $\overline{\lvert\Delta\omega^2\rvert}$; values $2.105\times10^{-5}$, $\infty$, `N20 topo`. CSV files were not modified.

### B3. Embedded table cells outside math mode

**File/location:** `manuscript/manuscript.md` Tables 1–10 (lines 206–500).

**Before:** `| Topological | 2.1315 ± 0.0211 | 2.1817 ± 0.0242 | -0.0116 ± 0.0074 | 2.1566 × 10^{-3} |`.

**After:** cells wrapped in math: `$2.1315 \pm 0.0211$`, `$-0.0116 \pm 0.0074$`, `$2.1566 \times 10^{-3}$`; all numeric-only cells are now in math mode.

### B4. Figure fonts and labels inconsistent with the manuscript

**Files/locations:** `experiments/06_validation/build_manuscript_assets.py` lines 38, 49 and figure functions; `manuscript/figures/*.png`, `*.pdf`.

**Before:** `DejaVu Sans` with `dejavusans` math; labels `\lambda_D`, `R_s`, `|J_F|`, `N_{\mathrm{real}}=32`, `\Delta R_s`.

**After:** `DejaVu Serif` with `dejavuserif` math; labels $\lambda_{\mathrm{D}}$, $R_{\mathrm{s}}$, $G_{\mathrm{avg}}$, $\Delta R_{\mathrm{s}}$, $N_{\mathrm{real}} = 32$, $|J_{\mathrm{F}}|$, $|J_{\mathrm{R}}|$, $\lvert\Delta\omega^2\rvert$. All six figures rebuilt as PNG (300 dpi) and PDF.

### B5. Table 1 page size and numeric-column collisions

**File/locations:** `manuscript/manuscript.md` lines 206–207 (Table 1), 295–298 (Table 4), 331–337 (Table 6), 351–360 (Table 7); `manuscript/pdf_layout.lua` lines 45–53.

**Before:** Table 1 `dt` cell `0.05, 0.025, 0.0125, 0.00625` overlapped the Equilibration column; Table 4 `J_F`/`J_R` values wrapped and the two-row table split across pages; Table 7 confidence intervals wrapped onto two lines.

**After:** Table 1 moved from a landscape page to a normal A4 portrait page, with a compact table font, tighter column padding, and rebalanced column widths; the $\Delta t$ sweep values are separate math spans so they can wrap cleanly. Table 4 currents/conductance moved to the column headers with factor $(\times 10^{-3})$; Table 4 kept on one page with its caption via the PDF layout filter.

### B6. Monospace font with slashed zero in code spans

**File/location:** `manuscript/pdf_header.tex` lines 8–16.

**Before:** `\IfFontExistsTF{Consolas}{\setmonofont{Consolas}}{}`.

**After:** `Latin Modern Mono` (fallback Consolas); only genuine code identifiers and file paths remain monospace in the PDF.

## Major items

### M1. Bold vectors, matrices, and operators

**File/location:** `manuscript/manuscript.md` lines 64, 67, 76, 82, 108, 118, 120.

**Before:** `D = M^{-1/2} K M^{-1/2}`, `H_SSH = H_s + (t_1+t_2)I`, `Γ H_SSH Γ^{-1} = -H_SSH`, `\tilde{D}`, `\langle x x^T\rangle = T_ref K^+`.

**After:** $\mathbf{D} = \mathbf{M}^{-1/2}\mathbf{K}\mathbf{M}^{-1/2}$, $\mathbf{H}_{\mathrm{SSH}} = \mathbf{H}_{\mathrm{s}} + (t_1 + t_2)\mathbf{I}$, $\boldsymbol{\Gamma}\mathbf{H}_{\mathrm{SSH}}\boldsymbol{\Gamma}^{-1} = -\mathbf{H}_{\mathrm{SSH}}$, $\tilde{\mathbf{D}}$, $\langle\mathbf{x}\mathbf{x}^{\mathsf{T}}\rangle = T_{\mathrm{ref}}\mathbf{K}^{+}$; the strain matrix, Bloch matrix, chiral operator, and disorder perturbation are bold.

### M2. Differentials, exponential, and operators

**File/location:** `manuscript/manuscript.md` lines 46, 76, 79, 167.

**Before:** `v_n = dx_n/dt`, `q(k) = t_1 + t_2 e^{-ika}`, `\oint d\arg q(k)`, `c_1 = e^{-(\lambda/m)dt}`.

**After:** $v_n = \mathrm{d}x_n/\mathrm{d}t$, $q(k) = t_1 + t_2 \exp(-\mathrm{i}ka)$, $\oint \mathrm{d}\arg q(k)$, $c_1 = \exp[-(\lambda/m)\Delta t]$.

### M3. Pinning symbol inconsistency

**File/location:** `manuscript/manuscript.md` line 300, Table 5 lines 302–315.

**Before:** §4.3 wrote `κ_L = (0.7601, 3.2113)` while §2.3 defines $\kappa_1$, $\kappa_2$, and $\kappa_{\mathrm{R}}$.

**After:** §4.3 writes $\kappa_1 = 0.7601$, $\kappa_2 = 3.2113$, $\kappa_{\mathrm{R}} = 1.0$; Table 5 rows are $\kappa_1, \kappa_2$ (left pinning) and $\kappa_{\mathrm{R}}$ (right pinning). Caption defines $m_{\mathrm{L}}$, $m_{\mathrm{R}}$, $k_1$, and the pinning symbols.

### M4. Symbol collision between residual and bond extension

**File/location:** `manuscript/manuscript.md` lines 185, 188.

**Before:** residual $r$ in §3.2 collided with bond extension $r_n$ in §2.1.

**After:** residual is $\mathcal{R} = J_{\mathrm{O,L}} - J_{\mathrm{O,R}} - (E_{\mathrm{end}} - E_{\mathrm{start}})/t_{\mathrm{prod}}$; text uses $\mathcal{R}$ consistently.

### M5. Undefined or late-defined symbols

**File/location:** `manuscript/manuscript.md` lines 60, 76, 172, 442; abstract line 15.

- Added definitions of $T_{\mathrm{L}}$ and $T_{\mathrm{R}}$ at first use (line 60).
- Added lattice constant $a$ (set to unity in the numerical model) for $q(k)$ (line 76).
- Added definitions of $s$ and $n$ in $\mathrm{SE} = s/\sqrt{n}$ (line 172).
- Replaced undefined `k_B = k = 1` in Limitations with $k_{\mathrm{B}} = 1$ and masses, spring constants, and temperatures of order one (line 442).
- Defined $\Delta R = R_{\mathrm{s,topo}} - R_{\mathrm{s,primary}}$ at first use in the abstract (line 15).

### M6. Numerical consistency errors

**File/location:** `manuscript/manuscript.md` lines 15, 247, 266, 291, 323, 347, 353–360, 366.

- Line 323: "The 18% control rectification" contradicted $R_{\mathrm{s}} = +0.1684$; changed to 17%.
- Rounded $R_{\mathrm{s}}$ and $\Delta R$ to four decimal places in the abstract, text, and embedded tables: `-0.01164 ± 0.00743` → $-0.0116 \pm 0.0074$; `+0.01837 ± 0.00950` → $+0.0184 \pm 0.0095$; `-0.00847 ± 0.00453` → $-0.0085 \pm 0.0045$; `+0.16844 ± 0.00439` → $+0.1684 \pm 0.0044$; `-0.17691 ± 0.00513` → $-0.1769 \pm 0.0051$; confidence intervals rounded to four decimals.
- IPR: `0.78465` → $0.7847$; `0.882` → $0.8824$; Table 7 IPR values use four decimals ($0.8835, 0.8820, 0.8841, 0.8810, 0.8850, 0.8538, 0.8656, 0.6895$); text `0.866 ± 0.019` and `0.689 ± 0.052` → $0.8656 \pm 0.0193$ and $0.6895 \pm 0.0520$.
- Localization length `1.4427` → $1.443$; $N = 21$ mode frequencies `2.4999982, 2.5000018` → $2.499998, 2.500002$; Table 5 entry `1.430` → $1.43$; abstract force range `0.97–1.43` → $0.966$–$1.43$.

### M7. Terms and system labels inconsistent

**File/location:** `manuscript/manuscript.md` lines 124, 283, 381–387, 493–497; `manuscript/tables/*.md`.

- `neighbour` → `neighbor`; `labelled` → `labeled`.
- `Primary` → `Primary control` in Table 8; `topo`/`primary`/`trivial` → `topological`/`primary control`/`trivial mirror` in Table 10; table system labels match prose.

### M8. Equation numbering and cross-references

**File/location:** `manuscript/manuscript.md` display equations lines 49–232.

- Added equation numbers (1)–(19) to all 19 display equations.
- Added `Eq. (3)` reference at line 64 and `Eq. (11)` reference at line 221.
- Display and inline definitions of $R_{\mathrm{s}}$, $G_{\mathrm{avg}}$, $\Delta R$, $\sigma_{R_{\mathrm{s}}}$, and the mirror null now use the same symbols.

## Minor items

### m1. Visible file names with underscores in table captions

**File/location:** `manuscript/manuscript.md` table captions lines 204, 249, 268, 293, 302, 329, 349, 376, 488.

**Before:** `Full table: [tables/table5_phase3_transport.md](...)`.

**After:** `Full table: [Markdown](...)` (or `baseline`, `mirror contrasts`, `disorder`, `paired contrasts`) so the rendered PDF shows no raw underscores in captions.

### m2. `inf` and scientific notation in full tables

**File/location:** `manuscript/tables/table2_topology_diagnostics.md`, `table1_protocols.md`, others.

**Before:** `inf`, `2.319e-10`, `120 x 1.0e5 steps`.

**After:** $\infty$, $2.319\times10^{-10}$, $120 \times 1.0 \times 10^{5}$ steps; CSV values preserved.

### m3. Inconsistent table header symbols

**File/location:** `manuscript/manuscript.md` lines 331, 490; `manuscript/tables/table6_phase3_mode_audit.md`.

**Before:** Table 6 headers `β topo`, `R_s topo`; Table 10 header `SE`; Table 6 full table `F_{\mathrm{rms},L1}`.

**After:** $\beta_{\mathrm{topo}}$, $R_{\mathrm{s,topo}}$, $\beta_{\mathrm{primary}}$, $R_{\mathrm{s,primary}}$; $\mathrm{SE}$; $F_{\mathrm{rms},\mathrm{L1}}$, $F_{\mathrm{rms},\mathrm{L2}}$, $F_{\mathrm{rms},\mathrm{R1}}$.

### m4. Absolute-value bars in Markdown tables

**File/location:** `manuscript/manuscript.md` tables; `manuscript/tables/*.md`.

**Before:** literal `|J_R|` inside pipe-table cells.

**After:** $\lvert J_{\mathrm{R}}\rvert$, $\lvert J_{\mathrm{F}}\rvert$, $\lvert\Delta\omega^2\rvert$ in table math; prevented pipe-column splitting.

### m5. Notation in supporting Markdown files

**File/location:** `manuscript/reproducibility.md` lines 118–123; `manuscript/publication_readiness_checklist.md` line 13.

**Before:** `` `ΔE_bath = (m/2)(v_after^2 - v_before^2)` ``, `` `R_s = ...` ``, `` `R_s,topo + R_s,triv = 0` ``.

**After:** $\Delta E_{\mathrm{bath}} = \frac{m}{2}[(v_{\mathrm{after}})^2 - (v_{\mathrm{before}})^2]$, $R_{\mathrm{s}} = (\lvert J_{\mathrm{F}}\rvert - \lvert J_{\mathrm{R}}\rvert)/(\lvert J_{\mathrm{F}}\rvert + \lvert J_{\mathrm{R}}\rvert)$, $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}} = 0$.

## Cross-check: manuscript – figures – tables – code

| Quantity | Manuscript | Figures | Tables (Markdown) | Code / data key |
|---|---|---|---|---|
| On-site quartic | $\lambda_{\mathrm{D}}$ | $\lambda_{\mathrm{D}}$ | $\lambda_{\mathrm{D}}$ | `lamD` / `lambda_D` |
| Signed rectification | $R_{\mathrm{s}}$ | $R_{\mathrm{s}}$ | $R_{\mathrm{s}}$ | `R_s` |
| Average conductance | $G_{\mathrm{avg}}$ | $G_{\mathrm{avg}}$ | $G_{\mathrm{avg}}$ | `G_avg` |
| Forward/reverse current | $J_{\mathrm{F}}$, $J_{\mathrm{R}}$ | $J_{\mathrm{F}}$, $J_{\mathrm{R}}$ | $J_{\mathrm{F}}$, $J_{\mathrm{R}}$ | `J_forward`, `J_reverse` / `fwd`, `rev` |
| Bath temperatures | $T_{\mathrm{L}}$, $T_{\mathrm{R}}$ | — | $T_{\mathrm{L}}$, $T_{\mathrm{R}}$ | `T_L`, `T_R` (in docs); `T_hot`/`T_cold` in code |
| Timestep | $\Delta t$ | $\Delta t$ | $\Delta t$ | `dt` |
| Boltzmann constant | $k_{\mathrm{B}}$ | — | — | `k_B` |
| Boundary pinning | $\kappa_1$, $\kappa_2$, $\kappa_{\mathrm{R}}$ | — | $\kappa_1$, $\kappa_2$, $\kappa_{\mathrm{R}}$ | `pinning_left_2`, `pinning_right` |
| RMS quartic force | $F_{\mathrm{rms}}$ | $F_{\mathrm{rms}}$ | $F_{\mathrm{rms}}$ | `rms_onsite_*` |
| Realizations | $N_{\mathrm{real}}$ | $N_{\mathrm{real}}$ | $N_{\mathrm{real}}$ | `n_real` |
| Edge-mode IPR | $\mathrm{IPR}$ | $\mathrm{IPR}$ | $\mathrm{IPR}$ | `ipr` |
| Disorder strength | $\sigma$ | $\sigma$ | $\sigma$ | `sigma` |

## Not present / not changed

- `\kappa_{\mathrm{eq}}` does not occur in the repository; no substitution was needed.
- The manuscript is dimensionless; no temperatures in kelvin or $\mathrm{W\,m^{-1}\,K^{-1}}$ units occur, so unit-spacing edits were not applicable. Percent signs are rendered as `\%` inside math.
- `manuscript/references.bib` has 12 entries, no raw `_` or `^`, and all entries are cited; no BibTeX change was needed.
- Root archival reports (`MASTERPLAN.md`, `RESEARCH_AUDIT.md`, logs) were not rewritten; they are not part of the manuscript build.

## Verification

- `python experiments/06_validation/build_manuscript_assets.py` — rebuilt all figures and Markdown tables; CSV files unchanged.
- `python manuscript/build_pdf.py` — built `manuscript/manuscript.pdf` with exit code 0 and no LaTeX warnings.
- PDF check: 19 pages, all A4 portrait; 6 embedded PNG images; fonts are Latin Modern serif/math and Latin Modern Mono. The title block is centered, and Table 1 and its caption are on a normal portrait page with no column overlap.
- Raw `_`/`^` check: zero outside math in all 12 `manuscript/tables/*.md`; remaining visible underscores in the PDF belong only to genuine code identifiers/file paths (`p_less_zero`, JSON paths).
- `git diff 2aa7dc7 -- data figures` is empty; no simulation was run.
