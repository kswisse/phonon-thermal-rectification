# Final Publication-Readiness Checklist

**Manuscript:** *Bulk Topology and Nonlinear Thermal Rectification in an SSH-Inspired Phononic Chain: A Critical Validation Study*  
**Assessment basis:** normal peer-reviewed computational physics standards for a specialized journal.  
**Scope:** classical 1D dimensionless chains; no new simulations; claims restricted to the existing Phase I–VI data.

## 1. Blocker items

| Status | Item | Resolution |
|---|---|---|
| **Resolved** | Original causal claim that bulk topology independently causes or does not cause rectification | The manuscript explicitly does not make this claim. Table 9 marks the independent bulk-topology contribution as unresolved. |
| **Resolved** | Phase III control presented as a topology test | The control is identified as confounded by terminal mass, pinning, LDOS, and boundary nonlinear force. |
| **Resolved** | Phase II statistic presented with an unclear magnitude/mirror convention | The mirror null is defined as $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}} = 0$, and the same-bias signed difference is reported separately as not the mirror test. Both baseline estimates (1–2% point estimates) are reported as compatible with zero at the approximate 95% level. |
| **Resolved** | Inaccurate claim that the exact-work residual is identically zero at small timesteps | The total-energy balance residual compares exact thermostat work with the observed energy change and can include finite-timestep BAOAB drift. Residuals are reported as `0.00348%` and `0.000745%`, not zero. |

**Current blockers: none.** If the authors later decide to claim that bulk topology has no independent effect, a clean matched-boundary control would become a blocker. The present manuscript avoids that claim.

## 2. Required items

| Status | Item | Location / note |
|---|---|---|
| **Resolved** | Complete manuscript structure: title, abstract, keywords, introduction/literature review, model/theory, methods, results, discussion, limitations, conclusion, references | `manuscript/manuscript.md` |
| **Resolved** | Verified mathematical basis of the SSH invariant and finite-size edge-state classification | Sections 2.2 and 4.1; Table 2; Figure 1 |
| **Resolved** | Corrected Phase II statistical convention and 1–2% point estimates compatible with zero | Section 4.2; Table 3; Figure 2 |
| **Resolved** | Phase III confound interpretation | Section 4.3; Tables 4–5; Figure 3 |
| **Resolved** | Phase IV normalization differences reported accurately; no causal attribution to pinning alone | Section 4.4; Table 6; Figure 4 |
| **Resolved** | Phase V limitations stated, including on-site nonlinearity breaking chiral symmetry | Sections 4.5 and 6; Table 7; Figure 5 |
| **Resolved** | Phase VI convergence and exact-work numbers reported accurately | Section 4.6; Table 8; Figure 6 |
| **Resolved** | Integrator configuration differences across phases explained | Section 3.3; Table 1 |
| **Resolved** | Publication-quality figures (300 dpi PNG + vector PDF) | `manuscript/figures/` |
| **Resolved** | Final data tables (CSV + Markdown) | `manuscript/tables/` |
| **Resolved** | References with verified bibliographic details | `manuscript/manuscript.md`; `manuscript/references.bib` |
| **Resolved** | Reproducibility instructions | `manuscript/reproducibility.md` |
| **Resolved** | Evidence-status separation between verified findings, supported interpretations, and unresolved hypotheses | Section 4.7; Table 9 |
| **Resolved** | No new simulations; original data and scripts preserved | Git checkpoint `bc7435a`; build script only writes under `manuscript/` |
| **Open — submission metadata** | Author names, affiliations, corresponding author, funding, competing interests, author contributions | Must be supplied by the submitting authors; not available in the repository. |

**Scientific required items: complete.** Only author/submission metadata remain.

## 3. Optional items

| Status | Item | Comment |
|---|---|---|
| Optional | Clean pinning-free control with matched terminal masses, harmonic LDOS at both contacts, and boundary nonlinear-force distributions | Would upgrade the paper from a validation study to a direct causal test. Not required for the present claims. |
| Optional | Equivalence test (TOST) for the Phase II mirror null | Would strengthen the null statement. The present text says only "consistent with zero." |
| Optional | Bond anharmonicity in the Phase V mechanical SSH chain | Would test a nonlinearity that does not itself break the chiral symmetry. |
| Optional | Dynamic NNN disorder in the mechanical SSH chain | Currently harmonic only. |
| Optional | Larger `N` and finite-size extrapolation | Would test whether the finite-size edge-mode degeneracy changes the conclusion. |
| Optional | More seeds for the Phase II sweep and baseline | Would sharpen the small baseline rectification estimates. |
| Optional | Journal-specific LaTeX formatting and cover letter | Standard submission work; not a scientific gap. |

## 4. Stopping rule

The scientific minimum for a defensible submission is reached:

- No unresolved blocker.
- All scientific required items resolved.
- All claims traceable to inspected code/data or verified references.
- No new simulations needed for the claims made.
- Only author metadata and journal-template work remain.

Do not expand the simulation campaign. If the authors want a direct claim about bulk topology, the one missing experiment is a genuinely matched-boundary control, not a larger factorial design.
