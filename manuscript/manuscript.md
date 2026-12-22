# Bulk Topology and Nonlinear Thermal Rectification in an SSH-Inspired Phononic Chain: A Critical Validation Study

**Author:** Nguyen Dinh Trong Khang

**Affiliation:** Independent Researcher, Ho Chi Minh City, Vietnam

**Corresponding author:** nguyendinhtrongkhang2212@gmail.com

**Manuscript status:** prepared from repository checkpoint `bc7435a`; no new simulations were run for this manuscript.

---

## Abstract

We test whether bulk phonon topology provides an independent contribution to nonlinear thermal rectification in a classical one-dimensional mass–spring chain. The binary isotope superlattice (BISL) maps exactly onto the Su–Schrieffer–Heeger (SSH) model, and its topological phase supports a boundary-localized mode inside the bulk gap. We reanalyze Phase I–VI simulations of this system and of a uniform-mass mechanical SSH variant, using nonequilibrium molecular dynamics with Langevin reservoirs and on-site or bond anharmonicity. The SSH mapping and winding classification are verified. At the chain size used for rectification, $N = 20$, however, the finite chain has one in-gap mode in both the topological and trivial mass orders; only its location differs. The clean baseline gives small rectification point estimates of 1–2% ($R_{\mathrm{s,topo}} = -0.0116 \pm 0.0074$ and $R_{\mathrm{s,triv,mirror}} = +0.0184 \pm 0.0095$); both are compatible with zero at the approximate 95% level. Using the correct mirror-symmetry null, the baseline contrast is $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv,mirror}} = +0.0067 \pm 0.0121$, consistent with zero; the same-bias signed difference $-0.0300 \pm 0.0121$ is not the mirror test. A previously reported large control effect, $\Delta R = R_{\mathrm{s,topo}} - R_{\mathrm{s,primary}} = -0.1769 \pm 0.0051$, is shown to be confounded: the control changes the terminal mass, adds boundary pinning, and reduces the boundary nonlinear root-mean-square force from $23.77$ to $0.966\text{--}1.43$. Under four per-system bond-anharmonicity normalizations, the control's $+0.1843 \pm 0.0068$ rectification falls to $-0.0085$ to $-0.0246$, while the topological chain changes from $-0.0106 \pm 0.0087$ to $+0.0086$ to $+0.0205$. In the mechanical SSH chain, chirality-preserving disorder protects the linear edge-mode frequency and localization, but rectification still decays to $-0.0125 \pm 0.0120$ at disorder strength $0.6$; on-site disorder retains $-0.0573 \pm 0.0175$. Timestep refinement gives exact discrete thermostat-work residuals from $0.0501\%$ at $\Delta t = 0.05$ to $0.000745\%$ at $\Delta t = 0.00625$, with stable rectification. The existing data therefore do not establish an independent bulk-topology contribution. The decisive test requires a control that matches both terminal spectra and boundary nonlinear force distributions.

**Keywords:** topological phonons; Su–Schrieffer–Heeger model; thermal rectification; nonequilibrium molecular dynamics; anharmonicity; disorder; numerical validation

---

## 1. Introduction and Literature Review

Thermal rectification is the asymmetric transport of heat under a reversal of the temperature bias. In classical lattices, it requires both asymmetry and nonlinearity; a harmonic chain with symmetric baths satisfies reciprocity and has zero rectification. Foundational studies proposed nonlinear-lattice models for a thermal rectifier and a thermal diode [11,12]. Reviews of phononic devices and low-dimensional heat transport describe many routes to rectification, including mass grading, asymmetric contacts, interfaces, and nonlinear potentials [7–9]. Most proposed mechanisms are boundary or bulk asymmetries that are not associated with a topological invariant.

Topological phononics adds a different concept: a bulk band invariant can require boundary-localized modes inside a gap [4–6]. The one-dimensional SSH model is the simplest realization. Su, Schrieffer, and Heeger introduced the dimerized tight-binding chain to describe polyacetylene [2,3]. In the SSH model, the Bloch Hamiltonian has chiral symmetry, and a nonzero winding number separates two dimerization patterns. A semi-infinite chain in the nontrivial phase has a zero-energy boundary state. This bulk–boundary correspondence is reviewed in Refs. [4,5]. The phononic analogue replaces electronic site amplitudes by mass-weighted displacements and hoppings by inverse masses or spring constants [6].

Alseiari and Hilke studied thermal rectification in a BISL and showed that its nonzero strain modes map exactly onto an SSH chain [1]. They reported rectification of order a few percent at $N = 20$ and a larger current magnitude when the cold reservoir is placed on the edge-state side. That observation is a useful starting point, but it does not by itself separate two mechanisms. A boundary-localized mode changes the local density of states and the nonlinear force at the contact. A bulk topological invariant may also change the spectrum or the response to disorder. With a finite chain, termination and topology are not independent: the number and position of boundary modes depend on both the bulk phase and how the chain ends.

This distinction is the central question of the present work. We ask whether the existing Phase I–VI data support a claim that bulk topology contributes independently to nonlinear thermal rectification. We do not expand the simulation campaign. Instead, we audit the model, the control construction, the anharmonicity normalization, the disorder model, and the numerical validation. The main results are:

1. The BISL–SSH mapping, winding number, and edge-state classification are verified. At $N = 20$, however, both mass orders have one in-gap mode, so the clean baseline cannot isolate bulk topology from boundary termination.
2. The Phase II mirror control is consistent with zero under the correct mirror-symmetry null. The previously quoted contrast used unsigned rectification magnitudes and did not state the convention clearly.
3. The large Phase III control effect is not a topology effect. The control changes the terminal mass, adds strong boundary pinning, and strongly modifies the boundary density of states and nonlinear force.
4. The Phase IV result depends on how bond anharmonicity is normalized. No single normalization matches both systems, and the large control rectification disappears under all four tested normalizations.
5. In the Phase V mechanical SSH chain, chiral disorder protection of the linear edge mode does not imply protection of nonlinear rectification. The model also has important differences from the BISL and its on-site quartic term breaks chiral symmetry in the dynamics.
6. Phase VI timestep refinement and exact discrete thermostat-work balance validate the numerical protocol. The exact work residual decreases approximately linearly with timestep, and the reported rectification is stable within statistical error.

The manuscript is organized as follows. Section 2 defines the models and the observables. Section 3 describes the numerical methods and the differences between phase protocols. Section 4 presents the audited results. Section 5 synthesizes what is verified, what is interpretation, and what remains unresolved. Section 6 lists limitations, and Section 7 concludes.

---

## 2. Physical Model and Theoretical Framework

### 2.1 Classical oscillator chain

All quantities are dimensionless. We set the Boltzmann constant $k_{\mathrm{B}} = 1$ and use masses, spring constants, and temperatures of order one. No material units or quantum statistics are implied. The chain has $N$ sites with displacements $x_{n}(t)$, velocities $v_n = \mathrm{d}x_n/\mathrm{d}t$, and masses $m_{n}$. Its potential energy is

$$
U = \sum_{n=1}^{N} \left( \frac{1}{2}\kappa_n x_n^2 + \lambda_{\mathrm{D}} x_n^4 \right) + \sum_{n=1}^{N-1} \left[ \frac{k_n}{2} r_n^2 + \frac{\alpha_n}{3} r_n^3 + \frac{\beta_n}{4} r_n^4 \right], \qquad r_n = x_{n+1} - x_n . \qquad (1)
$$

Here $\kappa_{n}$ is an optional on-site harmonic pinning, $\lambda_{\mathrm{D}}$ is the on-site quartic coefficient, $k_{n}$ is the harmonic bond spring, and $\alpha_{n}$, $\beta_{n}$ are cubic and quartic bond coefficients. In the BISL baseline, $\kappa_{n} = \alpha_{n} = \beta_{n} = 0$ and $k_{n} = 1$. The BISL masses alternate as $m_{\mathrm{odd}} = m_{1}$ and $m_{\mathrm{even}} = m_{2}$; in zero-based array order, even indices have mass $m_{1}$ and odd indices have mass $m_{2}$. The topological choice is $m_{1} = 0.5, m_{2} = 2.0$; the trivial mirror choice is $m_{1} = 2.0, m_{2} = 0.5$.

The equations of motion with Langevin baths on the two terminal sites are

$$
m_n \ddot{x}_n = -\frac{\partial U}{\partial x_n} - \lambda_n \dot{x}_n + \sqrt{2\lambda_n T_n}\,\xi_n(t), \qquad \left\langle \xi_n(t)\xi_m(t')\right\rangle = \delta_{nm}\delta(t - t'). \qquad (2)
$$

where $\lambda_{n} = \lambda$ on sites $1$ and $N$ and zero in the interior, and $T_{1} = T_{\mathrm{L}}$, $T_{N} = T_{\mathrm{R}}$, where $T_{\mathrm{L}}$ and $T_{\mathrm{R}}$ are the left and right bath temperatures. The local kinetic temperature is $T_n = m_n \langle v_n^2\rangle$. This bath convention follows Ref. [1]: friction acts as $-\lambda_n v_n$ in the mass equation, so the effective friction per unit mass is $\lambda_{n}/m_{n}$. With unequal terminal masses this matters, and it differs from an unscaled per-mass Langevin term. For on-site quartic anharmonicity, $\partial U/\partial x_n$ contains $4\lambda_{\mathrm{D}} x_n^3$.

### 2.2 BISL–SSH mapping and topological invariant

The harmonic BISL dynamical matrix is $\mathbf{D} = \mathbf{M}^{-1/2}\mathbf{K}\mathbf{M}^{-1/2}$, with eigenvalues $\omega_{j}^{2}$ and mass-weighted eigenvectors $u_{j}$; the physical displacement is $\mathbf{x} = \mathbf{M}^{-1/2}\mathbf{u}$. The strain matrix of the $N - 1$ nonzero modes is [1] (Eq. (3))

$$
\left(\mathbf{H}_{\mathrm{s}}\right)_{nn} = -\left(\frac{1}{m_n} + \frac{1}{m_{n+1}}\right), \qquad \left(\mathbf{H}_{\mathrm{s}}\right)_{n,n-1} = \frac{1}{m_n}, \qquad \left(\mathbf{H}_{\mathrm{s}}\right)_{n,n+1} = \frac{1}{m_{n+1}}. \qquad (3)
$$

With $t_{1} = 1/m_{2}$, $t_{2} = 1/m_{1}$, the matrix $\mathbf{H}_{\mathrm{SSH}} = \mathbf{H}_{\mathrm{s}} + (t_1 + t_2)\mathbf{I}$ is the SSH chain with zero diagonal and alternating hoppings $t_{1}, t_{2}, t_{1}, \ldots$. Its eigenvalues satisfy

$$
E_j = t_1 + t_2 - \omega_j^2 . \qquad (4)
$$

The Bloch Hamiltonian in the two-site unit cell is $\mathbf{H}(k) = \begin{pmatrix} 0 & q(k) \\ q(k)^{*} & 0 \end{pmatrix}$ with $q(k) = t_1 + t_2 \exp(-\mathrm{i}ka)$, where $a$ is the lattice constant (set to unity in the numerical model). The winding number is

$$
\nu = \frac{1}{2\pi}\oint_{\mathrm{BZ}} \mathrm{d}\arg q(k). \qquad (5)
$$

With the orientation used in the code and in Ref. [1], $\nu = 1$ when $t_{2} > t_{1}$ (that is, $m_{1} < m_{2}$) and $\nu = 0$ when $t_{1} > t_{2}$. The sign depends on the unit-cell convention; the absolute value distinguishes the two phases. The SSH Hamiltonian has chiral symmetry $\boldsymbol{\Gamma}\mathbf{H}_{\mathrm{SSH}}\boldsymbol{\Gamma}^{-1} = -\mathbf{H}_{\mathrm{SSH}}$ with $\boldsymbol{\Gamma} = \mathrm{diag}(+1, -1, +1, \ldots)$. For an infinite or semi-infinite chain in the nontrivial phase, a zero-energy edge state exists at $E = 0$, which maps to $\omega_{\mathrm{edge}}^{2} = t_{1} + t_{2}$.

The finite-size classification is essential here. $N$ masses produce $N - 1$ strain sites. For $N = 20$, the strain chain has $19$ sites, an odd number. Such a chain has one zero-energy state for any $t_{1} \ne t_{2}$; it is on the left for $t_{1} < t_{2}$ and on the right for $t_{1} > t_{2}$. The two mass orders are mirror images, not a topological chain versus a chain without an edge mode. For $N = 21$, the strain chain has $20$ sites: the topological phase has two hybridized edge states near $E = 0$, while the trivial phase has none. This distinction is verified in Section 4.1 and is the reason a clean $N = 20$ comparison cannot by itself identify a bulk-topology contribution.

### 2.3 Boundary-resonance control and nonlinear-force diagnostic

The Phase III control family keeps the trivial bulk ($m_{1} = 2.0, m_{2} = 0.5$, winding zero) and modifies the first two masses, the first spring, and on-site boundary pinning to place an in-gap mode at $\omega^{2} = 2.5$. The decaying profile is fixed by a parameter $u$:

$$
\mathbf{x} = [u,\, 1,\, -1/4,\, -1/4,\, 1/16,\, 1/16,\, \ldots]. \qquad (6)
$$

For given boundary masses $m_{1}^{\prime}, m_{2}^{\prime}$ and first spring $k_{1}$, the left pinning values that satisfy the boundary equations at $\omega^{2} = 2.5$ are

$$
\kappa_1 = 2.5\,m_1^{\prime} - k_1\frac{u - 1}{u}, \qquad \kappa_2 = 2.5\,m_2^{\prime} - 1.25 + k_1(u - 1), \qquad (7)
$$

and a right pinning $\kappa_{\mathrm{R}}$ pushes the trivial chain's right boundary mode into the upper band. The primary control uses $m_{1}^{\prime} = 0.5$, $m_{2}^{\prime} = 1.219389$, $k_{1} = 0.75$, $u = 2.883806$, $\kappa_{\mathrm{R}} = 1.0$, and the remaining bulk masses from the trivial pattern. It is chosen to match the topological mode frequency, inverse participation ratio (IPR), localization length, first-site weight, and contact weight $C_1 = m_1 X_1^2$ for a mass-normalized mode $\mathbf{X}$.

Matching one mode does not guarantee matching the whole boundary spectrum. We therefore compute the boundary local density of states (LDOS) in three windows: acoustic ($\omega^{2} \le \omega_{\mathrm{lo}}^{2}$), in-gap ($\omega_{\mathrm{lo}}^{2} < \omega^{2} < \omega_{\mathrm{hi}}^{2}$), and optical ($\omega^{2} \ge \omega_{\mathrm{hi}}^{2}$). We also estimate the boundary nonlinear force in the harmonic equilibrium ensemble at $T_{\mathrm{ref}} = 1$. For a Gaussian displacement with variance $\sigma_{x}^{2} = \langle x_{i}^{2}\rangle$,

$$
F_{\mathrm{rms},i} = 4\lambda_{\mathrm{D}}\sqrt{\langle x_i^6\rangle} = 4\lambda_{\mathrm{D}}\sqrt{15}\,\sigma_x^3 . \qquad (8)
$$

The covariance follows from the harmonic stiffness matrix as $\langle \mathbf{x}\mathbf{x}^{\mathsf{T}}\rangle = T_{\mathrm{ref}}\mathbf{K}^{+}$, using the pseudo-inverse for the translational zero mode. This diagnostic measures the local strength of the quartic force at each bath contact. It is not a fit to the transport data.

### 2.4 Mechanical SSH model and disorder classes

Phase V uses a different model to test the role of chiral symmetry. It is a uniform-mass mechanical SSH chain with $N = 19$, mass $m = 1$, alternating springs $t_{1} = 0.5$, $t_{2} = 2.0$, and on-site pinnings chosen so that every diagonal stiffness equals $c = t_{1} + t_{2} = 2.5$:

$$
\kappa_i = c - \sum_{\text{adjacent bonds}} k_j . \qquad (9)
$$

With this choice, $\mathbf{D} = c\mathbf{I} + \tilde{\mathbf{D}}$ and $\tilde{\mathbf{D}}$ is purely off-diagonal between sublattices, so $\boldsymbol{\Gamma}(\mathbf{D} - c\mathbf{I})\boldsymbol{\Gamma}^{-1} = -(\mathbf{D} - c\mathbf{I})$ exactly. The ordered chain has an edge mode at $\omega^{2} = c = 2.5$.

Three disorder classes are compared, all with the same Frobenius norm $\lVert \Delta\mathbf{D}\rVert_{\mathrm{F}}$ per realization:

- **STS (chiral-preserving):** bond strengths are reduced as $t_n \to t_n(1 - \sigma u_n)$ with $u_{n} \sim \mathcal{U}(0,1)$, and the pinnings are recomputed from the constant-diagonal rule. The chiral symmetry remains exact.
- **On-site (chiral-breaking):** ordered springs are kept and nonnegative random pinning is added, drawn from $\lvert\mathcal{N}(0,1)\rvert$ and scaled to the STS perturbation norm. Nonnegativity keeps the stiffness matrix positive semidefinite.
- **Next-nearest-neighbor (NNN, chiral-breaking):** random next-nearest-neighbor springs are added with the same Frobenius norm. This class is used for harmonic diagnostics only because the transport integrator has no NNN force.

Transport in Phase V uses the same on-site quartic term $\lambda_{\mathrm{D}} = 0.1$ as the BISL baseline. This detail is important: the static dynamical matrix of the STS chain is chiral, but the on-site quartic potential in the equations of motion is not invariant under the chiral transformation. Phase V therefore tests whether a chiral linear spectrum protects nonlinear rectification when the nonlinearity itself breaks that symmetry.

### 2.5 Heat current, conductance, and rectification

The steady-state bond current is

$$
J_{n+1/2} = -\frac{1}{2}\left\langle (v_n + v_{n+1}) V'_n(r_n)\right\rangle , \qquad V'_n(r) = k_n r + \alpha_n r^2 + \beta_n r^3 . \qquad (10)
$$

The sign convention is fixed by the continuity equation: positive $J$ flows from left to right. Let $J_{\mathrm{F}}$ be the mean current with the hot bath on the left ($T_{\mathrm{L}} = 1.5, T_{\mathrm{R}} = 0.5$) and $J_{\mathrm{R}}$ the mean current with the hot bath on the right ($T_{\mathrm{L}} = 0.5, T_{\mathrm{R}} = 1.5$). The signed rectification coefficient, average conductance, and rectification magnitude are

$$
R_{\mathrm{s}} = \frac{\left|J_{\mathrm{F}}\right| - \left|J_{\mathrm{R}}\right|}{\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|}, \qquad G_{\mathrm{avg}} = \frac{\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|}{2\Delta T}, \qquad R = \left|R_{\mathrm{s}}\right|, \qquad \Delta T = 1 . \qquad (11)
$$

Thus $R_{\mathrm{s}} < 0$ means that the reverse bias carries the larger current magnitude. For the topological $N = 20$ chain, the edge mode is on the left; $R_{\mathrm{s}} < 0$ therefore means a larger current when the cold reservoir is on the edge-state side. For the trivial mirror, the edge mode is on the right and the sign of $R_{\mathrm{s}}$ is reversed. We always report the signed currents $J_{\mathrm{F}}$ and $J_{\mathrm{R}}$ together with $R_{\mathrm{s}}$.

The $\lambda_{\mathrm{D}}$ sweep uses the on-site quartic model from Ref. [1]. Phase IV adds bond anharmonicity. The bond potential is

$$
V_n(r) = \frac{k_n}{2}r^2 + \frac{\alpha_n}{3}r^3 + \frac{\beta_n}{4}r^4 . \qquad (12)
$$

To compare on-site and bond nonlinearity, we match the root-mean-square nonlinear force in the harmonic equilibrium ensemble at $T_{\mathrm{ref}} = 1$. For uniform bond coefficients, this gives

$$
4\lambda_{\mathrm{D}}\sqrt{\langle x_i^6\rangle_{\mathrm{mean}}} = \beta\sqrt{\langle r_n^6\rangle_{\mathrm{mean}}}. \qquad (13)
$$

Because the two sides weight sites and bonds differently, no unique normalization exists. Phase IV therefore tests four criteria: global RMS force, boundary-local RMS force, edge-mode-projected quartic coefficient, and total anharmonic energy. Their definitions are given in Section 4.4.

---

## 3. Numerical Methods

### 3.1 Langevin integration

All transport simulations use the BAOAB splitting of Langevin dynamics [10]. One step of size $\Delta t$ applies a half kick, a half drift, an exact Ornstein–Uhlenbeck velocity update, another half drift, and a final half kick. For a terminal site coupled to a bath with temperature $T_{\mathrm{b}}$ and friction $\lambda$, the velocity update is

$$
v \leftarrow c_1 v + c_2 \eta , \qquad c_1 = \exp\left[-\frac{\lambda}{m}\Delta t\right], \qquad c_2 = \sqrt{\frac{T_{\mathrm{b}}}{m}\left(1 - c_1^2\right)}, \qquad (14)
$$

with $\eta$ a standard normal random variable. The BAOAB scheme is second-order accurate for configurational sampling and is stable for the timesteps used here. The production kernel uses Numba with `fastmath=True`. The validation and normalization-audit kernels use `fastmath=False` and track the discrete thermostat work exactly. The maximum normal-mode frequency satisfies $\Delta t\,\omega_{\mathrm{max}} \approx 0.07$ at $\Delta t = 0.05$, well below the stability limit; the convergence tests in Section 4.6 check the remaining discretization error.

Each trajectory starts from zero displacement and velocities drawn from a Gaussian at the mean temperature with the correct masses. Equilibration is discarded. Production is divided into blocks; each trajectory reports the mean bond current and the block series. The tabulated error bar on a current is the standard error of independent trajectory means, $\mathrm{SE} = s/\sqrt{n}$, where $s$ is the sample standard deviation of the trajectory means and $n$ is the number of trajectories, not the within-trajectory block standard error. Block diagnostics are used only to check that the production window is long enough and that block correlations are small.

### 3.2 Exact thermostat work and energy balance

In a BAOAB step, the thermostat (O) update changes only the kinetic energy of the terminal site. The exact energy injected by the left bath in one update is

$$
\Delta E_{\mathrm{L}} = \frac{m_1}{2}\left[(v_1^{+})^2 - (v_1^{-})^2\right], \qquad (15)
$$

and similarly for the right bath. The exact discrete powers are $J_{\mathrm{O,L}} = \sum \Delta E_{\mathrm{L}} / t_{\mathrm{prod}}$ and $J_{\mathrm{O,R}} = -\sum \Delta E_{\mathrm{R}} / t_{\mathrm{prod}}$, where $t_{\mathrm{prod}} = N_{\mathrm{steps}} \Delta t$. We define the total-energy balance residual as

$$
\mathcal{R} = J_{\mathrm{O,L}} - J_{\mathrm{O,R}} - \frac{E_{\mathrm{end}} - E_{\mathrm{start}}}{t_{\mathrm{prod}}} . \qquad (16)
$$

This residual compares the net thermostat work with the observed change in the physical system energy. The thermostat-step energy exchange $\Delta E$ is recorded exactly, but BAOAB at finite timestep does not exactly conserve the physical Hamiltonian: the deterministic kick and drift steps can add finite-timestep energy drift. That drift is part of $\mathcal{R}$, so $\mathcal{R}$ is not identically zero even when the thermostat work is recorded exactly. We report the residual normalized by $\lvert J\rvert$; it decreases with timestep in Phase VI. This check is more precise than the continuous bath-power proxy

$$
J_{\mathrm{bath},i} = \lambda_i\left(\frac{T_i}{m_i} - \langle v_i^2\rangle\right), \qquad (17)
$$

because the two terms in the proxy are each of order $\lambda T/m \approx 0.03$, much larger than the net current of order $2 \times 10^{-3}$. Small sampling noise in $\langle v_i^2\rangle$ therefore produces large relative fluctuations in the proxy even when the discrete balance residual is small. Phase VI uses the exact discrete work for its convergence assessment.

### 3.3 Protocols and integrator differences across phases

The phases use different numerical settings. Table 1 summarizes them. Three differences matter for interpretation:

1. **Production versus validation kernels.** Phases II–V and the long Phase VI runs use `fastmath=True` and $\Delta t = 0.05$. Phase III revalidation, the Phase IV normalization audit, and the Phase VI timestep validation use `fastmath=False` and exact discrete work. Phase III revalidation uses $\Delta t = 0.025$ and shorter physical times than the original Phase III production run. The two Phase III protocols agree within error, but only the revalidation has exact work diagnostics.
2. **Phase IV audit kernel.** The normalization audit uses a separate bond-quartic kernel with a scalar $\beta$ and no cubic term. It uses $\Delta t = 0.025$, $2 \times 10^{5}$ equilibration time, $4 \times 10^{5}$ production time, and 80 blocks. Its absolute $R_{\mathrm{s}}$ values should not be mixed with the longer $\Delta t = 0.05$ Phase IV production run.
3. **Phase V expansion.** The first eight disorder realizations come from the pilot run with $5 \times 10^{5}$ equilibration and production time, 100 blocks, and four trajectories per direction. The 24 new realizations use $2.5 \times 10^{5}$ equilibration and production time, 50 blocks, and two trajectories per direction. The per-realization $R_{\mathrm{s}}$ estimates combine both sets. This makes the Phase V precision heterogeneous and is a limitation of the existing dataset.

**Table 1.** Simulation protocols by phase. Full parameters are in the [Markdown table](tables/table1_protocols.md); machine-readable values are in the [CSV table](tables/table1_protocols.csv).

| Phase | System | $N$ | Potential | $\Delta t$ | Equilibration | Production | Seeds/direction | Integrator |
|-------|--------------|----:|--------------|----------------------------:|--------------|--------------|------------|----------|
| I | BISL harmonic | $20, 21$ | harmonic | — | — | — | — | exact diagonalization |
| II | BISL baseline | $20$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ steps | $120 \times 10^{5}$ steps | $8$ | BAOAB, `fastmath=True` |
| II | BISL sweep | $20$ | on-site, $\lambda_{\mathrm{D}} = 0$–0.4 | $0.05$ | $1.5 \times 10^{7}$ steps | $80 \times 10^{5}$ steps | $3$ | BAOAB, `fastmath=True` |
| III | BISL paired | $20$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ steps | $120 \times 10^{5}$ steps | 32 (topo, primary); 16 (other controls) | BAOAB, `fastmath=True` |
| III-r | BISL revalidation | $20$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.025$ | $3.0 \times 10^{5}$ time | $6.0 \times 10^{5}$ time, 120 blocks | $32$ | BAOAB, `fastmath=False`, exact work |
| IV | BISL anharmonicity | $20$ | on-site or bond | $0.05$ | $2.0 \times 10^{7}$ steps | $120 \times 10^{5}$ steps | 24 (topo); 16 (primary) | BAOAB, `fastmath=True` |
| IV-a | BISL normalization audit | $20$ | on-site or bond quartic | $0.025$ | $2.0 \times 10^{5}$ time | $4.0 \times 10^{5}$ time, 80 blocks | $16$ | BAOAB, `fastmath=False` |
| V | Mechanical SSH | $19$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $5.0 \times 10^{5}$ (pilot); $2.5 \times 10^{5}$ (new) | same as equilibration | 4 (pilot); 2 (new); 32 realizations | BAOAB, `fastmath=True` |
| VI | BISL convergence | $20$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ or $4.0 \times 10^{7}$ steps | $120$ or $240 \times 10^{5}$ steps | $4$ | BAOAB, `fastmath=True` |
| VI-dt | BISL timestep validation | $20$ | on-site, $\lambda_{\mathrm{D}} = 0.1$ | $0.05, 0.025, 0.0125, 0.00625$ | $3.0 \times 10^{5}$ time | $3.0 \times 10^{5}$ time, 100 blocks | $8$ | BAOAB, `fastmath=False`, exact work |

### 3.4 Statistical treatment

The baseline and production error bars propagate independent forward and reverse current errors by the delta method. For the rectification coefficient of Eq. (11),

$$
\sigma_{R_{\mathrm{s}}}^2 = \left(\frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{F}}\right|}\right)^2\sigma_{\mathrm{F}}^2 + \left(\frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{R}}\right|}\right)^2\sigma_{\mathrm{R}}^2, \qquad \frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{F}}\right|} = \frac{2\left|J_{\mathrm{R}}\right|}{\left(\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|\right)^2}, \qquad \frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{R}}\right|} = -\frac{2\left|J_{\mathrm{F}}\right|}{\left(\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|\right)^2}. \qquad (18)
$$

Phase III revalidation uses a paired bootstrap over independent seed indices with 10,000 resamples for $R_{\mathrm{s}}$ and for $\Delta R = R_{\mathrm{s,topo}} - R_{\mathrm{s,primary}}$. Phase V uses 5,000 bootstrap resamples over 32 disorder realizations. The quantity stored as `p_less_zero` in the Phase V summary is the fraction of paired realization differences below zero; it is not a p-value and is reported only as a descriptive fraction.

The Phase II mirror comparison needs special care because the trivial mass order is the spatial mirror of the topological chain. Mirror symmetry maps forward bias in the topological chain to reverse bias in the trivial chain, and it reverses the sign of $R_{\mathrm{s}}$. The null hypothesis for a pure boundary-resonance effect is therefore

$$
R_{\mathrm{s,topo}} + R_{\mathrm{s,triv,mirror}} = 0, \qquad (19)
$$

not $R_{\mathrm{s,topo}} - R_{\mathrm{s,triv}} = 0$. We report both contrasts and state which one is the mirror test. We do not perform an equivalence test (TOST) for the null; a non-significant difference is not proof of equivalence.

No simulation is used to estimate the Phase IV $\beta$ values. They follow from the harmonic covariance at $T_{\mathrm{ref}} = 1$, using the pseudo-inverse of the stiffness matrix. The four criteria are: (i) match the global mean RMS nonlinear force; (ii) match the force at the first boundary site/bond; (iii) match the quartic coefficient projected onto the in-gap mode; and (iv) match the total anharmonic energy at $T_{\mathrm{ref}}$.

---

## 4. Results

### 4.1 Phase I: mapping, winding, and finite-size edge classification

The BISL–SSH eigenvalue mapping holds to better than $10^{-10}$ in the unit tests, and the numerical winding integral agrees with the analytic classification $\nu = 1$ for $m_{1} = 0.5, m_{2} = 2.0$ and $\nu = 0$ for $m_{1} = 2.0, m_{2} = 0.5$. The bulk gap is $\omega^{2} \in (1, 4)$ for both mass orders.

Table 2 and Figure 1 summarize the edge-mode diagnostics. The $N = 20$ topological chain has one in-gap mode at $\omega^{2} = 2.5$, $\omega = 1.58114$, with $\mathrm{IPR} = 0.7847$, localization length $\xi = 1.443$, and $99.61\%$ of its weight on the left four sites. The trivial mass order has the same frequency, IPR, and localization length, but the mode is on the right ($99.61\%$ weight on the right four sites). For $N = 21$, the topological chain has two hybridized edge modes at $\omega^{2} = 2.499998$ and $2.500002$ with $\mathrm{IPR} = 0.3923$ and about $49.8\%$ weight on each edge; the trivial chain has no in-gap mode.

**Table 2.** Phase I topology and edge-mode diagnostics. The $N = 20$ trivial chain is a mirror of the topological chain and also has one in-gap mode. Full table: [Markdown](tables/table2_topology_diagnostics.md).

| Configuration | $N$ | $m_{1}, m_{2}$ | $t_{1}, t_{2}$ | $\nu$ | Gap $\omega^{2}$ | $n_{\mathrm{edge}}$ | Edge mode(s) |
| ------------ | ----: | ------- | ------- | ---: | ------ | ------: | -------------------- |
| N20 topo | $20$ | $0.5, 2.0$ | $0.5, 2.0$ | $1$ | $(1, 4)$ | $1$ | $\omega = 1.58114$, $\mathrm{IPR} = 0.7847$, left |
| N20 triv | $20$ | $2.0, 0.5$ | $2.0, 0.5$ | $0$ | $(1, 4)$ | $1$ | $\omega = 1.58114$, $\mathrm{IPR} = 0.7847$, right |
| N21 topo | $21$ | $0.5, 2.0$ | $0.5, 2.0$ | $1$ | $(1, 4)$ | $2$ | $\omega^{2} = 2.499998, 2.500002$, $\mathrm{IPR} = 0.3923$ |
| N21 triv | $21$ | $2.0, 0.5$ | $2.0, 0.5$ | $0$ | $(1, 4)$ | $0$ | none |

![Figure 1](figures/fig1_model_topology.png)

**Figure 1.** (a) BISL dispersion for $t_{1} = 0.5, t_{2} = 2.0$. The shaded region is the gap $\omega^{2} \in (1,4)$; the star marks the in-gap edge mode at $\omega = \sqrt{2.5}$. (b) Spatial mode weight $p_{n}$ versus site index $n$ for the $N = 20$ topological and trivial mirror in-gap modes. The topological mode is localized at the left boundary; the trivial mirror mode is localized at the right boundary. (c) Bloch trajectory $q(k)$ in the complex plane. The winding differs between the two mass orders, but the $N = 20$ finite chain has one in-gap mode in both cases.

The finite-size result is the key limitation of the clean $N = 20$ comparison. The winding number and the bulk gap are topological, but the presence of exactly one boundary mode at $N = 20$ is not. A difference between the two mass orders at fixed $N = 20$ can therefore come from the boundary termination and local contact spectrum, even when the bulk winding differs.

### 4.2 Phase II: baseline rectification, anharmonicity, and the mirror null

At the baseline point ($N = 20$, $T_{\mathrm{L}} = 1.5$, $T_{\mathrm{R}} = 0.5$, $\lambda = 0.01$, $\lambda_{\mathrm{D}} = 0.1$, $\Delta t = 0.05$, eight seeds per direction), the topological chain gives $J_{\mathrm{F}} = +2.1315 \times 10^{-3} \pm 2.11 \times 10^{-5}$, $J_{\mathrm{R}} = -2.1817 \times 10^{-3} \pm 2.42 \times 10^{-5}$, and $R_{\mathrm{s}} = -0.0116 \pm 0.0074$. The trivial mirror gives $J_{\mathrm{F}} = +2.2024 \times 10^{-3} \pm 2.78 \times 10^{-5}$, $J_{\mathrm{R}} = -2.1229 \times 10^{-3} \pm 3.02 \times 10^{-5}$, and $R_{\mathrm{s}} = +0.0184 \pm 0.0095$. These are small point estimates of about 1–2%, and the signs match the expectation that the reverse bias carries more current when the cold reservoir is on the edge-state side. Both estimates are compatible with zero at the approximate 95% level, so the baseline does not establish statistically significant rectification.

**Table 3.** Phase II baseline currents ($\times 10^{-3}$) and the mirror contrast. The mirror null is the sum of the two signed coefficients because mirror symmetry reverses the sign. The same-bias difference is not the mirror test. Full tables: [baseline](tables/table3_phase2_baseline.md), [mirror contrasts](tables/table3b_phase2_mirror_contrasts.md).

| System | $J_{\mathrm{F}}$ | $\lvert J_{\mathrm{R}}\rvert$ | $R_{\mathrm{s}}$ | $G_{\mathrm{avg}}$ |
| ---------- | ----------: | ----------: | ------------: | ----------: |
| Topological | $2.1315 \pm 0.0211$ | $2.1817 \pm 0.0242$ | $-0.0116 \pm 0.0074$ | $2.1566 \times 10^{-3}$ |
| Trivial mirror | $2.2024 \pm 0.0278$ | $2.1229 \pm 0.0302$ | $+0.0184 \pm 0.0095$ | $2.1626 \times 10^{-3}$ |

| Contrast | Estimate | Standard error | Interpretation |
| ------------------ | ---------: | ---------------: | ------------------------------ |
| Mirror null $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}}$ (unpaired) | $+0.00673$ | $0.01206$ | Consistent with zero ($z = 0.56$) |
| Mirror null (paired by seed index) | $+0.00684$ | $0.00835$ | Consistent with zero ($z = 0.82$) |
| Same-bias signed difference $R_{\mathrm{s,topo}} - R_{\mathrm{s,triv}}$ | $-0.03001$ | $0.01206$ | Not the mirror null ($z = -2.49$) |

Figure 2 shows the $\lambda_{\mathrm{D}}$ sweep and the baseline comparison. In the harmonic limit $\lambda_{\mathrm{D}} = 0$, $R_{\mathrm{s}} = +0.0010 \pm 0.0131$ for the topological chain and $+0.0011 \pm 0.0131$ for the trivial mirror, consistent with reciprocity. The average conductance decreases from about $2.48 \times 10^{-3}$ at $\lambda_{\mathrm{D}} = 0$ to $1.23\text{--}1.25 \times 10^{-3}$ at $\lambda_{\mathrm{D}} = 0.4$. With only three seeds per point, the sweep does not establish a monotonic growth of $R_{\mathrm{s}}$ with $\lambda_{\mathrm{D}}$; the values scatter within roughly $\pm 0.05$. The baseline point estimates are consistent in order of magnitude with the few-percent rectification reported in Ref. [1], but their uncertainties include zero.

The earlier project report quoted $\Delta R = -0.0068 \pm 0.012$ for the mirror control. That number is the negative of the difference of unsigned magnitudes, $-(\lvert R_{\mathrm{s,topo}}\rvert - \lvert R_{\mathrm{s,triv}}\rvert)$. It has the same absolute value as the mirror null because $R_{\mathrm{s,triv}} > 0$, but the sign convention was not stated and the formula was labeled as a difference rather than a sum. The same-bias signed difference is $-0.0300 \pm 0.0121$, about $2.5\sigma$ from zero. It measures the sign reversal under mirroring and must not be interpreted as a topological advantage. The mirror null itself is consistent with zero, although eight seeds give limited power and no equivalence test was performed.

![Figure 2](figures/fig2_phase2_baseline.png)

**Figure 2.** Phase II baseline and anharmonicity sweep. (a) Signed $R_{\mathrm{s}}$ versus $\lambda_{\mathrm{D}}$ for the topological and trivial mirror chains ($n = 3$). (b) Average conductance. (c) Baseline $R_{\mathrm{s}}$ ($n = 8$) with the mirror-null annotation. (d) Baseline current magnitudes; the two systems are nearly mirror images.

### 4.3 Phase III: revalidation and the boundary confound

The Phase III revalidation uses $\Delta t = 0.025$, 32 independent seeds per direction, $3 \times 10^{5}$ equilibration time, and $6 \times 10^{5}$ production time, with `fastmath=False` and exact discrete work. The topological chain gives $R_{\mathrm{s}} = -0.0085 \pm 0.0045$ (95% bootstrap CI $[-0.0158, -0.0010]$; exact work residuals $+0.0128\%$ forward and $-0.0081\%$ reverse). The primary control gives $R_{\mathrm{s}} = +0.1684 \pm 0.0044$ (95% CI $[+0.1610, +0.1754]$; residuals $+0.00357\%$ and $+0.00246\%$). The paired difference is $\Delta R = -0.1769 \pm 0.0051$ (95% CI $[-0.1872, -0.1672]$). These values agree with the original $\Delta t = 0.05$ production run, which gave $R_{\mathrm{s}} = -0.0077 \pm 0.0046$ for the topological chain and $+0.1691 \pm 0.0049$ for the control.

**Table 4.** Phase III revalidated transport ($\Delta t = 0.025$, $n = 32$ seeds per direction, exact discrete work). Full table: [Markdown](tables/table5_phase3_transport.md).

| System | $J_{\mathrm{F}}$ ($\times 10^{-3}$) | $J_{\mathrm{R}}$ ($\times 10^{-3}$) | $R_{\mathrm{s}}$ | 95% bootstrap CI | $G_{\mathrm{avg}}$ ($\times 10^{-3}$) |
|--------------|------------------:|------------------:|----------------------:|------------------------|--------------------:|
| Topological | $+2.1190$ | $-2.1552$ | $-0.0085 \pm 0.0045$ | $[-0.0158, -0.0010]$ | $2.1371$ |
| Primary control | $+2.4311$ | $-1.7302$ | $+0.1684 \pm 0.0044$ | $[+0.1610, +0.1754]$ | $2.0806$ |

The large difference is not a bulk-topology effect. Table 5 and Figure 3 give the boundary audit. The control matches the topological in-gap mode frequency ($\omega = 1.58114$, $\omega^{2} = 2.5$), IPR ($0.7858$ versus $0.7847$), localization length ($1.427$ versus $1.443$), first-site weight ($0.8801$ versus $0.8824$), and contact weight ($C_{1} = 0.750$), all within $1\%$. It does so by changing the first two masses, the first spring, and the terminal mass, and by adding strong pinning. The right terminal mass changes from $2.0$ to $0.5$; the first spring changes from $1.0$ to $0.75$; and the pinning values are $\kappa_1 = 0.7601$, $\kappa_2 = 3.2113$, and $\kappa_{\mathrm{R}} = 1.0$, compared with zero in the topological chain. The primary control therefore has a different boundary termination and a different harmonic contact spectrum.

**Table 5.** Harmonic mode matching and boundary audit for the Phase III systems. RMS forces are the harmonic-ensemble quartic force at $T_{\mathrm{ref}} = 1$. $\mathrm{L1}$, $\mathrm{R1}$ are the first left and right sites; $m_{\mathrm{L}}$, $m_{\mathrm{R}}$ are the terminal masses; $k_1$ is the first bond spring; $\kappa_1$, $\kappa_2$, and $\kappa_{\mathrm{R}}$ are the boundary pinning values. Full table: [Markdown](tables/table6_phase3_mode_audit.md).

| Quantity | Topological | Primary control |
| --- | ---: | ---: |
| $\omega$ / $\omega^{2}$ | $1.58114 / 2.5$ | $1.58114 / 2.5$ |
| $\mathrm{IPR}$ | $0.7847$ | $0.7858$ |
| $\xi$ | $1.443$ | $1.427$ |
| $p_{1}$ | $0.8824$ | $0.8801$ |
| $C_{1}$ | $0.7500$ | $0.7500$ |
| $m_{\mathrm{L}}, m_{\mathrm{R}}$ | $0.5, 2.0$ | $0.5, 0.5$ |
| $k_{1}$ | $1.0$ | $0.75$ |
| $\kappa_{1}$, $\kappa_{2}$ (left pinning) | $0, 0$ | $0.7601, 3.2113$ |
| $\kappa_{\mathrm{R}}$ (right pinning) | $0$ | $1.0$ |
| $F_{\mathrm{rms}}$ at $\mathrm{L1}$, $\mathrm{R1}$ | $23.77, 23.77$ | $0.966, 1.43$ |
| Left LDOS (acoustic, gap, optical) | $0.236, 0.750, 0.014$ | $0.0067, 0.750, 0.243$ |
| Right LDOS (acoustic, gap, optical) | $0.944, 0, 0.056$ | $0.071, 0, 0.929$ |

![Figure 3](figures/fig3_phase3_control_audit.png)

**Figure 3.** Phase III revalidation and boundary audit. (a) Signed $R_{\mathrm{s}}$ with 95% bootstrap CIs. (b) RMS on-site quartic force at the left sites $\mathrm{L1}\text{--}\mathrm{L4}$ and right site $\mathrm{R1}$, on a logarithmic scale. (c) Boundary LDOS weights in the acoustic, in-gap, and optical windows. The primary control matches one in-gap mode but not the full boundary spectrum or nonlinear force.

The boundary nonlinear force falls by factors of about $25$ at the left contact and $17$ at the right contact. The left optical LDOS weight rises from $1.4\%$ to $24.3\%$, while the right acoustic weight falls from $94.4\%$ to $7.1\%$ and the right optical weight rises from $5.6\%$ to $92.9\%$. The harmonic conductance of the two systems differs by about $2.3\%$ ($J_{\mathrm{harm}} = 2.477 \times 10^{-3} \pm 4.9 \times 10^{-5}$ for the topological chain versus $2.419 \times 10^{-3} \pm 3.5 \times 10^{-5}$ for the control). The $17\%$ control rectification is therefore associated with a contact whose quartic force and spectral weight are very different from the topological contact. It is not evidence that a trivial bulk resonance outperforms a topological edge state, and the negative $\Delta R$ is not evidence for a topological advantage either. The Phase IV audit tests this interpretation directly.

### 4.4 Phase IV: normalization dependence of bond anharmonicity

The Phase IV normalization audit compares the on-site quartic model with bond quartic models under four matching criteria at $T_{\mathrm{ref}} = 1$. The criteria are: global RMS nonlinear force, boundary-local RMS force at the first site/bond, edge-mode-projected quartic coefficient, and total anharmonic energy. The matched coefficients differ strongly between systems and criteria. For the topological chain, $\beta = 3.115$ (global), $6.138$ (boundary), $0.1645$ (edge), and $5.579$ (energy). For the primary control, $\beta = 3.088$ (global), $0.3985$ (boundary), $1.866$ (edge), and $5.727$ (energy). Thus no single $\beta$ can match both systems under all criteria, and even the global and energy criteria differ by about a factor of two.

**Table 6.** Phase IV normalization audit (16 seeds per direction, $\Delta t = 0.025$). $\beta$ is the matched bond quartic coefficient; the on-site model has $\lambda_{\mathrm{D}} = 0.1$ and $\beta = 0$. Full table: [Markdown](tables/table7_phase4_norm_audit.md).

| Model / normalization | $\beta_{\mathrm{topo}}$ | $R_{\mathrm{s,topo}}$ | $\beta_{\mathrm{primary}}$ | $R_{\mathrm{s,primary}}$ |
|------------------------|---------------------:|-------------------:|-----------------------:|---------------------:|
| On-site quartic | $0$ | $-0.0106 \pm 0.0087$ | $0$ | $+0.1843 \pm 0.0068$ |
| Bond, global RMS force | $3.115$ | $+0.0179 \pm 0.0069$ | $3.088$ | $-0.0148 \pm 0.0059$ |
| Bond, boundary RMS force | $6.138$ | $+0.0086 \pm 0.0075$ | $0.3985$ | $-0.0085 \pm 0.0083$ |
| Bond, edge-mode projection | $0.1645$ | $+0.0205 \pm 0.0055$ | $1.866$ | $-0.0090 \pm 0.0064$ |
| Bond, total energy | $5.579$ | $+0.0086 \pm 0.0059$ | $5.727$ | $-0.0246 \pm 0.0050$ |

![Figure 4](figures/fig4_phase4_normalization.png)

**Figure 4.** Phase IV normalization audit. (a) Signed $R_{\mathrm{s}}$ for the on-site model and four bond-quartic normalizations. (b) Matched $\beta$ values. The control's large positive rectification disappears under all bond normalizations, and the required $\beta$ depends strongly on both system and criterion.

The primary control's $+0.1843 \pm 0.0068$ rectification under on-site quartic anharmonicity collapses to between $-0.0085$ and $-0.0246$ under the four bond normalizations. The topological chain changes from $-0.0106 \pm 0.0087$ to between $+0.0086$ and $+0.0205$. The original Phase IV run, which used one common topological-matched $\beta = 3.115$ for both systems, also found that the primary control becomes negative ($R_{\mathrm{s}} = -0.0140 \pm 0.0052$) while the topological chain becomes positive ($+0.00865 \pm 0.00383$). The exact sign and magnitude of the small bond-anharmonicity results are model-dependent, but the large positive control effect is not robust. The large positive control effect appears in the tested on-site-quartic boundary-modified configuration. It does not persist under the four tested bond-quartic normalization alternatives. The existing experiments do not isolate the individual causal contributions of asymmetric pinning and anharmonic potential. The Phase IV result is therefore consistent with the Phase III boundary confound, but it does not prove its cause and does not establish a generic advantage of a trivial boundary resonance.

### 4.5 Phase V: localization robustness does not imply rectification robustness

The mechanical SSH chain has $N = 19$, uniform mass, $t_{1} = 0.5$, $t_{2} = 2.0$, $c = 2.5$, and boundary pinnings that keep the diagonal constant. The ordered anharmonic baseline gives $R_{\mathrm{s}} = -0.0861 \pm 0.0090$, while the ordered harmonic chain gives $R_{\mathrm{s}} = +0.0100 \pm 0.0216$, consistent with zero. The ordered edge mode has $\omega^{2} = 2.5$, $\mathrm{IPR} = 0.8824$, and first-site weight $0.9375$.

**Table 7.** Phase V expanded disorder study ($N_{\mathrm{real}} = 32$ realizations per condition). The in-window column is the fraction of realizations with the edge mode within $\lvert\omega^2 - c\rvert < 0.15$; IPR is the mean edge-mode inverse participation ratio; $R_{\mathrm{s}}$ is the mean per-realization rectification with a 95% bootstrap CI. Full tables: [disorder](tables/table8_phase5_disorder.md), [paired contrasts](tables/table8b_phase5_paired.md).

| $\sigma$ | Class | In-window | $\mathrm{IPR}$ | $R_{\mathrm{s}}$ (95% CI) |
|------|----------|------------:|----------------:|--------------------------:|
| $0.1$ | STS | $1.00$ | $0.8835$ | $-0.0845$ $[-0.1011, -0.0689]$ |
| $0.1$ | On-site | $0.94$ | $0.8820$ | $-0.0882$ $[-0.1042, -0.0725]$ |
| $0.2$ | STS | $1.00$ | $0.8841$ | $-0.0594$ $[-0.0732, -0.0453]$ |
| $0.2$ | On-site | $0.56$ | $0.8810$ | $-0.0867$ $[-0.1023, -0.0721]$ |
| $0.4$ | STS | $1.00$ | $0.8850$ | $-0.0399$ $[-0.0631, -0.0185]$ |
| $0.4$ | On-site | $0.22$ | $0.8538$ | $-0.0395$ $[-0.0659, -0.0104]$ |
| $0.6$ | STS | $1.00$ | $0.8656$ | $-0.0125$ $[-0.0355, +0.0109]$ |
| $0.6$ | On-site | $0.03$ | $0.6895$ | $-0.0573$ $[-0.0914, -0.0247]$ |

![Figure 5](figures/fig5_phase5_disorder.png)

**Figure 5.** Phase V disorder study ($N_{\mathrm{real}} = 32$). (a) Mean edge-mode frequency shift from mid-gap. (b) Edge-mode IPR; the dashed line is the ordered value. (c) Signed rectification with 95% bootstrap CIs. (d) Paired difference $R_{\mathrm{s,onsite}} - R_{\mathrm{s,STS}}$ with 95% CI. Linear localization is protected by the STS symmetry; nonlinear rectification is not.

The STS class preserves the chiral symmetry to numerical precision: the maximum chiral residual is $8.9 \times 10^{-16}$, the mean $\lvert\Delta\omega^2\rvert$ is at the $10^{-16}$ level, and the edge mode stays inside the window in all 32 realizations for all $\sigma$. At $\sigma = 0.6$, the STS IPR is still $0.8656 \pm 0.0193$, while the on-site class drops to $0.6895 \pm 0.0520$ and is in-window in only $1/32$ realizations. The spectral and localization protection is therefore verified.

Rectification behaves differently. At $\sigma = 0.1$, both classes are near the ordered value. At $\sigma = 0.2$, the paired difference is $-0.0273 \pm 0.0117$ (95% CI $[-0.0503, -0.0058]$), meaning the on-site class retains a larger magnitude. At $\sigma = 0.4$, the paired difference vanishes ($+0.0004 \pm 0.0161$, CI $[-0.0285, +0.0332]$). At $\sigma = 0.6$, the STS rectification decays to $-0.0125 \pm 0.0120$, with a CI that includes zero, while the on-site class remains $-0.0573 \pm 0.0175$; the paired difference is $-0.0447 \pm 0.0210$ (95% CI $[-0.0866, -0.0047]$). The fraction of negative paired differences is $21/32 = 0.656$ at $\sigma = 0.6$; it is a descriptive fraction, not a p-value.

The model has limits that prevent a general conclusion about topology. It is a uniform-mass mechanical SSH chain, not the BISL. Only one symmetry-preserving disorder class (bond softening) is simulated. The NNN class is used only for harmonic diagnostics. Most importantly, the transport dynamics uses an on-site quartic potential, which is not invariant under the chiral transformation even when the dynamical matrix is. The result is therefore a statement about this model: a chiral linear spectrum does not protect nonlinear rectification when the nonlinearity breaks the same symmetry. It is not a test of a fully chiral nonlinear Hamiltonian.

### 4.6 Phase VI: timestep convergence and energy balance

The Phase VI timestep validation uses $\Delta t = 0.05, 0.025, 0.0125, 0.00625$, eight seeds per direction, `fastmath=False`, and exact discrete OU work. The exact work residual is small and decreases approximately linearly with $\Delta t$. At $\Delta t = 0.05$, the maximum absolute residual is $0.0501\%$ for the topological chain and $0.0164\%$ for the primary control. It falls to $0.0109\%$ and $0.00345\%$ at $\Delta t = 0.025$, $0.00348\%$ and $0.00120\%$ at $\Delta t = 0.0125$, and $0.000745\%$ and $0.000236\%$ at $\Delta t = 0.00625$. This is the correct energy-balance check; the continuous bath-power proxy is much noisier because it subtracts two large terms of order $\lambda T/m$.

**Table 8.** Phase VI timestep validation. $R_{\mathrm{s}}$ uses eight seeds per direction. Residuals are exact discrete OU work relative to $\lvert J\rvert$. Full table: [Markdown](tables/table9_phase6_dt.md).

| $\Delta t$ | System | $R_{\mathrm{s}}$ | $\lvert J_{\mathrm{F}}\rvert$ ($\times 10^{-3}$) | $\lvert J_{\mathrm{R}}\rvert$ ($\times 10^{-3}$) | Max exact residual |
| ----: | --------------- | -----------------: | ---------: | ---------: | ------------- |
| $0.05$ | Topological | $-0.0022 \pm 0.0149$ | $2.151$ | $2.160$ | $0.0501\%$ |
| $0.05$ | Primary control | $+0.1824 \pm 0.0109$ | $2.478$ | $1.713$ | $0.0164\%$ |
| $0.025$ | Topological | $-0.0073 \pm 0.0125$ | $2.097$ | $2.128$ | $0.0109\%$ |
| $0.025$ | Primary control | $+0.1660 \pm 0.0135$ | $2.402$ | $1.718$ | $0.00345\%$ |
| $0.0125$ | Topological | $-0.0175 \pm 0.0108$ | $2.072$ | $2.145$ | $0.00348\%$ |
| $0.0125$ | Primary control | $+0.1766 \pm 0.0145$ | $2.410$ | $1.686$ | $0.00120\%$ |
| $0.00625$ | Topological | $-0.0084 \pm 0.0107$ | $2.144$ | $2.181$ | $0.000745\%$ |
| $0.00625$ | Primary control | $+0.1656 \pm 0.0112$ | $2.398$ | $1.717$ | $0.000236\%$ |

![Figure 6](figures/fig6_phase6_convergence.png)

**Figure 6.** Phase VI timestep validation. (a) Signed $R_{\mathrm{s}}$ versus timestep. (b) Maximum relative energy-balance residual on a log–log scale. (c) Forward and reverse current magnitudes. The residual decreases with timestep, while $R_{\mathrm{s}}$ stays within statistical error.

The topological $R_{\mathrm{s}}$ is consistent with zero at every timestep; its value at $\Delta t = 0.0125$ ($-0.0175 \pm 0.0108$) is a $1.6\sigma$ fluctuation, not a drift. The primary control stays between $+0.166$ and $+0.182$ across a factor-of-eight change in timestep, and the $\Delta t = 0.05$ to $0.025$ change ($+0.0164$) is about $0.95$ combined standard errors. The energy-balance residual is $0.01\%$ or better for $\Delta t \le 0.025$, which validates the integrator and thermostat implementation for these observables.

The separate Phase VI block-averaging runs use four trajectories per condition and direction with 120 or 240 blocks. The block-series lag-1 autocorrelations are small (mean values lie between about $-0.22$ and $+0.03$; the largest magnitude is $-0.223 \pm 0.040$ for the long-run primary reverse case, while most other values are consistent with zero), and the block standard error is stable under reblocking by factors of two, four, and eight. The interior bond-current profile is uniform to about $0.1\%$ relative standard deviation. The reservoir balance using the continuous proxy closes within its much larger sampling noise. One split-half drift diagnostic, primary reverse in the `main` condition, is $-2.18$ standard errors; the other main-condition drifts are between $-0.54$ and $+0.70$. We note this as a marginal diagnostic rather than a failure, because the exact work balance and the timestep study are the stronger checks. The Phase VI block runs are also shorter than the production Phase III runs and use `fastmath=True`, so they support the statistical protocol rather than replace the revalidated transport values.

### 4.7 Status of the main claims

Table 9 separates verified results, data-supported interpretations, and unresolved hypotheses. This separation is part of the result: the existing dataset contains strong numerical validation and a reproducible baseline, but it does not contain a clean causal test of bulk topology.

**Table 9.** Evidence status for the central claims.

| Status | Claim | Basis |
| --- | --- | --- |
| Verified | BISL strain modes map to SSH energies $E = t_{1} + t_{2} - \omega^{2}$; winding is $1$ for $m_{1} < m_{2}$ and $0$ for $m_{1} > m_{2}$ | Exact derivation and unit tests; Table 2 |
| Verified | At $N = 20$, both mass orders have one in-gap mode at $\omega^{2} = 2.5$, on opposite edges; at $N = 21$, topological has two and trivial has none | Eigenmode data and Figure 1 |
| Verified | Harmonic reciprocity and equal-temperature zero current hold within error | Table 10; Phase II and Phase VI checks |
| Verified | The baseline $N = 20$ system gives 1–2% rectification point estimates whose uncertainty includes zero; the mirror null is consistent with zero at $n = 8$ | Table 3; Figure 2 |
| Verified | The Phase III primary control matches one in-gap mode but changes terminal mass, pinning, LDOS, and boundary nonlinear force | Table 5; Figure 3 |
| Verified | The Phase IV matched $\beta$ is not unique; the primary control's large rectification disappears under all four bond normalizations | Table 6; Figure 4 |
| Verified | In the mechanical SSH chain, STS disorder preserves linear edge-mode frequency and localization; on-site disorder does not | Table 7; Figure 5 |
| Verified | Exact discrete OU work balance closes to $\le 0.05\%$ at $\Delta t = 0.05$ and improves with smaller $\Delta t$; rectification is timestep-stable within error | Table 8; Figure 6 |
| Supported interpretation | The large Phase III $\Delta R$ is not a bulk-topology effect; it is consistent with the boundary pinning and on-site quartic asymmetry, but the individual causal contributions are not isolated | Phase III audit plus Phase IV normalization collapse |
| Supported interpretation | In the Phase V model, chiral protection of the linear edge mode does not imply protection of nonlinear rectification | Table 7 and Figure 5; limited to the model tested |
| Unresolved | Whether bulk topology provides an independent contribution to rectification in a clean, fully matched control | No pinning-free control matches boundary nonlinear force and LDOS |
| Unresolved | Whether any topological protection of nonlinear rectification survives with a chiral-preserving nonlinear potential | Phase V uses on-site quartic, which breaks chiral symmetry dynamically |

---

## 5. Discussion

The baseline result is reproducible: a classical BISL with on-site quartic anharmonicity gives small rectification point estimates of 1–2% at the reference point, with signs expected from the edge-mode side; both estimates are compatible with zero at the approximate 95% level. The harmonic limit is reciprocal, and the mirror control is consistent with a pure boundary-resonance effect. These are useful benchmarks, and the mapping to the SSH model is exact. The problem is the next inferential step. Because the $N = 20$ finite chain has one in-gap mode in both winding sectors, a comparison of the two mass orders at that size does not isolate the bulk invariant. It compares two boundary terminations with different spectra.

The Phase III result shows how large an error this can create. The control was designed to match a single in-gap mode, and it does so accurately for frequency, IPR, localization length, first-site weight, and contact weight. But it also changes the right terminal mass and introduces pinning that suppresses the quartic force at both contacts. The control's $R_{\mathrm{s}} = +0.168$ is therefore not a property of a trivial bulk with the same boundary physics. It is a property of the tested strongly pinned, asymmetrically terminated contact. The Phase IV result narrows this argument: when the on-site quartic interaction is replaced by a bond quartic interaction, with four different per-system normalizations, the large positive control effect disappears under every tested normalization. A genuine topological advantage that is independent of the on-site potential would not be expected to behave this way. However, the existing experiments do not isolate the individual causal contributions of asymmetric pinning and anharmonic potential. The Phase IV behavior is consistent with a contact-anharmonicity effect, but it does not prove that the pinning causes it.

The original project hypothesis H3 was that chiral symmetry protects not only the linear edge mode but also its thermal rectification. The Phase V data do not support that statement in the model tested. Chiral-preserving bond disorder keeps the edge mode pinned at mid-gap and keeps its IPR nearly unchanged up to $\sigma = 0.6$. Yet the rectification falls steadily and becomes statistically compatible with zero at $\sigma = 0.6$, while the chiral-breaking on-site disorder retains a larger negative rectification. The result is not a contradiction of the bulk–boundary correspondence: the linear theorem is about the dynamical matrix, while rectification is a nonlinear steady-state observable with temperature and frequency-dependent occupation. The important lesson is that a linear topological invariant need not control a nonlinear transport coefficient.

The numerical work is a strength of the dataset. The exact discrete thermostat work avoids the noise of the continuous bath-power proxy, and the residual falls from $0.05\%$ to below $0.001\%$ as the timestep is reduced by a factor of eight. The primary rectification does not drift with timestep, and the topological rectification is consistent with zero at all tested timesteps. The block-averaging diagnostics show that the production window is adequate for the quoted precision, with one marginal split-half drift diagnostic noted above. These checks make the negative and confound findings credible: the large control effect is not a timestep artifact, and the decay of the Phase V rectification is not explained by integration error.

The practical implication is methodological. Claims that a topological edge mode enhances thermal rectification must control the boundary spectrum and the nonlinear force, not only a single mode frequency or IPR. This is especially important in one-dimensional chains, where the termination determines whether a boundary state exists. A defensible test would compare two chains with the same boundary mass, the same harmonic LDOS at both contacts, and the same boundary nonlinear-force distribution, while changing only the bulk winding. It would also use an anharmonicity that does not itself break the symmetry being claimed as protective. The present dataset does not contain that test. We therefore do not propose a large new campaign; we state the missing condition and leave it as a defined future experiment.

This conclusion is consistent with the broader phononics literature. Thermal rectification is known to be sensitive to contact asymmetry, nonlinearity, and spatial structure [7–9]. Topological phononics provides a rigorous classification of linear modes [4–6], but the transport consequences of that classification are not automatic. The BISL–SSH mapping [1] is exact for the harmonic strain matrix, and that is what makes the model attractive. The same mapping also shows why the interpretation must be careful: the topology lives in the bulk winding, while the observed rectification lives in a finite contact problem with nonlinear forces.

Finally, the evidence status in Table 9 sets the scope of the manuscript. We do not claim that bulk topology is irrelevant to thermal rectification. We claim that the existing data do not establish an independent contribution, and that one widely used control produces a large effect for reasons unrelated to the bulk invariant. This is a negative validation result with a constructive component: it identifies the conditions a decisive experiment must satisfy.

---

## 6. Limitations

The limitations below define the boundary of the claims. They do not weaken the numerical validation; they prevent over-interpretation.

1. **Classical and dimensionless model.** All results are for classical one-dimensional oscillator chains with $k_{\mathrm{B}} = 1$ and masses, spring constants, and temperatures of order one. There is no quantum statistics, no material-specific force field, no temperature scale in kelvin, and no experimental validation.
2. **Finite size.** The rectification calculations use $N = 20$ for the BISL and $N = 19$ for the mechanical SSH chain. At $N = 20$, both BISL winding sectors have one in-gap mode. The $N = 21$ diagnostic separates two versus zero edge modes, but it is not used for the transport runs. No thermodynamic-size extrapolation is available.
3. **The central causal question is unresolved.** The Phase III control changes the terminal mass, the first spring, and the boundary pinning. It matches one in-gap mode but not the boundary LDOS or the nonlinear force. The Phase IV audit confirms that the large control rectification is not robust to bond anharmonicity. A clean, pinning-free control with matched terminal masses, matched harmonic LDOS at both contacts, and matched boundary nonlinear-force distributions is still absent.
4. **No unique bond-anharmonicity normalization.** The four criteria in Phase IV give $\beta$ values that differ by up to an order of magnitude between systems. The small bond-anharmonicity $R_{\mathrm{s}}$ values are therefore model-dependent. The robust conclusion is the disappearance of the large positive primary-control effect, not the sign of the small residual.
5. **Phase V is a different model.** It uses a uniform-mass mechanical SSH chain with $N = 19$, not the BISL. It tests one symmetry-preserving disorder class (bond softening), while the NNN class is harmonic only. The transport potential is on-site quartic, which breaks chiral symmetry in the equations of motion. The result therefore concerns this model and this nonlinearity, not all chiral nonlinear systems.
6. **Phase V sampling is heterogeneous.** The 32 realizations combine eight pilot realizations (four trajectories per direction, longer run) with 24 new realizations (two trajectories per direction, shorter run). The per-realization precision is not uniform, and no separate timestep convergence study exists for the mechanical SSH chain. The `p_less_zero` label is a fraction of negative paired differences, not a p-value.
7. **Statistical scope.** The baseline mirror test has eight seeds per direction and no equivalence test. A non-significant mirror null is not proof that the topological and mirror chains are equivalent. The Phase III revalidation has 32 seeds per direction and paired bootstrap intervals, but its shorter physical time and $\Delta t = 0.025$ protocol differ from the original production run. The Phase VI block-averaging runs use four trajectories per condition and one split-half drift diagnostic is $-2.18$ standard errors.
8. **Integrator differences across phases.** Production runs use `fastmath=True` and $\Delta t = 0.05$; the Phase III revalidation, Phase IV audit, and Phase VI timestep study use `fastmath=False` and exact work. The Phase IV audit uses a separate bond kernel, and Phase V combines two production lengths. The reported checks validate the numerical implementation for the tested observables, but the phases are not a single uniform protocol.
9. **Scope of the negative result.** The absence of evidence for an independent bulk-topology contribution is not evidence of absence. A different chain length, boundary condition, nonlinear potential, or disorder class could show a topological effect. The manuscript establishes what the present data do and do not support.

---

## 7. Conclusion

We have completed a critical validation of the Phase I–VI phonon-topology dataset. The BISL–SSH mapping, winding number, and finite-size edge-state classification are correct. The baseline gives reproducible small rectification point estimates of 1–2%, compatible with zero at the approximate 95% level, and the harmonic and equal-temperature checks pass. The numerical core is sound: exact discrete thermostat work closes to $0.05\%$ or better, improves with timestep, and the revalidated rectification is stable.

The scientific interpretation is narrower than the original project hypothesis. The $N = 20$ chain cannot separate bulk topology from boundary termination because both winding sectors have one in-gap mode. The Phase II mirror null is consistent with zero when the correct sign convention is used. The large Phase III control effect is confounded by terminal mass, pinning, boundary LDOS, and boundary nonlinear force; it also disappears under all four bond-anharmonicity normalizations, and the existing experiments do not isolate the individual causal contributions of pinning and anharmonic form. In the Phase V mechanical SSH model, chiral disorder protection of the linear edge mode does not extend to nonlinear rectification. These findings do not show that bulk topology is irrelevant. They show that the existing evidence does not establish an independent topological contribution, and they identify the matched-boundary control required for a decisive test.

No new simulations are proposed as necessary for the claims made here. The manuscript is a validation and scope-setting study: it preserves the reproducible baseline, corrects the statistical and control interpretations, and defines the minimum conditions for a future causal test.

---

## Funding

This research received no external funding.

## Declaration of Competing Interests

The author declares no competing interests.

## CRediT Authorship Contribution Statement

Nguyen Dinh Trong Khang: Conceptualization, methodology, software, validation, formal analysis, investigation, data curation, visualization, project administration, writing – original draft, and writing – review & editing. The author was responsible for all aspects of the research.

## Data and Code Availability

The original scripts and data are preserved in the repository. The Git checkpoint before this manuscript is commit `bc7435a` (`checkpoint: validated Phases I-VI state before manuscript`). The manuscript assets were generated from saved processed outputs by `experiments/06_validation/build_manuscript_assets.py`, which does not run simulations and writes only under `manuscript/`.

Key inputs are `data/processed/phase1_summary.json`, `phase2_baseline_summary.json`, `phase2_lambdaD_sweep.json`, `phase3_revalidation.json`, `phase4_norm_audit.json`, `phase5_disorder_expanded.json`, and `phase6_dt_validation.json`. Raw per-trajectory data are in `data/raw/`. Full machine-readable tables are in `manuscript/tables/`. Reproduction instructions are in [reproducibility.md](reproducibility.md).

---

## Appendix A. Additional Validation Checks

Table 10 collects the harmonic-reciprocity, equal-temperature, and linear-response checks from the existing outputs. The harmonic entries have $\lvert R_{\mathrm{s}}\rvert/\mathrm{SE} \le 1.48$ across seven conditions. The equal-temperature current is $1.21 \times 10^{-5} \pm 5.09 \times 10^{-5}$. The ten-seed linear-response rerun at $\Delta T = 0.4$ gives $R_{\mathrm{s}} = -0.0066 \pm 0.0317$, consistent with the expected $R_{\mathrm{s}} \to 0$ limit. The earlier four-seed $\Delta T = 0.4$ value ($-0.096 \pm 0.035$) was a fluctuation and is superseded by the ten-seed rerun stored in `phase2_validation.json`.

**Table 10.** Validation checks from Phases II–V. Full table: [Markdown](tables/table10_validation_checks.md).

| Check | System | Condition | $n$ | Value | $\mathrm{SE}$ |
|---|---|---|---:|---:|---:|
| Harmonic reciprocity | topological | Phase II sweep, $\lambda_{\mathrm{D}} = 0$ | $3$ | $+0.00101$ | $0.01305$ |
| Harmonic reciprocity | trivial mirror | Phase II sweep, $\lambda_{\mathrm{D}} = 0$ | $3$ | $+0.00106$ | $0.01308$ |
| Harmonic reciprocity | topological | Phase III, $\lambda_{\mathrm{D}} = 0$ | $8$ | $-0.01366$ | $0.00922$ |
| Harmonic reciprocity | primary control | Phase III, $\lambda_{\mathrm{D}} = 0$ | $8$ | $+0.00278$ | $0.00898$ |
| Harmonic reciprocity | topological | Phase IV, harmonic | $24$ | $-0.00149$ | $0.00548$ |
| Harmonic reciprocity | primary control | Phase IV, harmonic | $16$ | $-0.00013$ | $0.00594$ |
| Harmonic reciprocity | mechanical SSH | Phase V, ordered harmonic | $8$ | $+0.01001$ | $0.02156$ |
| Equal temperature | topological | $T_{\mathrm{L}} = T_{\mathrm{R}} = 1$, $\lambda_{\mathrm{D}} = 0.1$ | $3$ | $J = 1.21 \times 10^{-5}$ | $5.09 \times 10^{-5}$ |
| Linear response | topological | $\Delta T = 0.4$, 10-seed rerun | $10$ | $-0.0066$ | $0.0317$ |

---

## References

1. A. Alseiari and M. Hilke, “Thermal rectification with topological edge states,” arXiv:2312.12374 [cond-mat.mes-hall] (2023). DOI: [10.48550/arXiv.2312.12374](https://doi.org/10.48550/arXiv.2312.12374).
2. W. P. Su, J. R. Schrieffer, and A. J. Heeger, “Solitons in polyacetylene,” Physical Review Letters **42**, 1698–1701 (1979). DOI: [10.1103/PhysRevLett.42.1698](https://doi.org/10.1103/PhysRevLett.42.1698).
3. W. P. Su, J. R. Schrieffer, and A. J. Heeger, “Soliton excitations in polyacetylene,” Physical Review B **22**, 2099–2111 (1980). DOI: [10.1103/PhysRevB.22.2099](https://doi.org/10.1103/PhysRevB.22.2099).
4. J. K. Asbóth, L. Oroszlány, and A. Pályi, *A Short Course on Topological Insulators: Band Structure and Edge States in One and Two Dimensions*, Lecture Notes in Physics **919** (Springer, Cham, 2016). DOI: [10.1007/978-3-319-25607-8](https://doi.org/10.1007/978-3-319-25607-8).
5. M. Z. Hasan and C. L. Kane, “Colloquium: Topological insulators,” Reviews of Modern Physics **82**, 3045–3067 (2010). DOI: [10.1103/RevModPhys.82.3045](https://doi.org/10.1103/RevModPhys.82.3045).
6. Y. Liu, X. Chen, and Y. Xu, “Topological Phononics: From Fundamental Models to Real Materials,” Advanced Functional Materials **30**, 1904784 (2020). DOI: [10.1002/adfm.201904784](https://doi.org/10.1002/adfm.201904784).
7. N. Li, J. Ren, L. Wang, G. Zhang, P. Hänggi, and B. Li, “Colloquium: Phononics: Manipulating heat flow with electronic analogs and beyond,” Reviews of Modern Physics **84**, 1045–1066 (2012). DOI: [10.1103/RevModPhys.84.1045](https://doi.org/10.1103/RevModPhys.84.1045).
8. R. Rurali, “A one-way street for phonon transport: past, present and future of solid-state thermal rectification,” Nano Express **5**, 011001 (2024). DOI: [10.1088/2632-959X/ad2a17](https://doi.org/10.1088/2632-959X/ad2a17).
9. S. Lepri, R. Livi, and A. Politi, “Thermal conduction in classical low-dimensional lattices,” Physics Reports **377**, 1–80 (2003). DOI: [10.1016/S0370-1573(02)00558-6](https://doi.org/10.1016/S0370-1573(02)00558-6).
10. B. Leimkuhler and C. Matthews, “Robust and efficient configurational molecular sampling via Langevin dynamics,” The Journal of Chemical Physics **138**, 174102 (2013). DOI: [10.1063/1.4802990](https://doi.org/10.1063/1.4802990).
11. M. Terraneo, M. Peyrard, and G. Casati, “Controlling the energy flow in nonlinear lattices: a model for a thermal rectifier,” Physical Review Letters **88**, 094302 (2002). DOI: [10.1103/PhysRevLett.88.094302](https://doi.org/10.1103/PhysRevLett.88.094302).
12. B. Li, L. Wang, and G. Casati, “Thermal Diode: Rectification of Heat Flux,” Physical Review Letters **93**, 184301 (2004). DOI: [10.1103/PhysRevLett.93.184301](https://doi.org/10.1103/PhysRevLett.93.184301).
