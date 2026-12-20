"""BAOAB Langevin integrator (numba) for the BISL chain.

Model (paper Eq. 11, verified in MASTERPLAN §3.5):
    m_i x_i'' = -dU/dx_i - lam_i x_i' + sqrt(2 lam_i T_i) xi_i,  <xi_i xi_j> = delta_ij delta(t-t')
lam_i = lambda on the two end masses only, 0 inside.

U = sum_n [ k_n/2 r_n^2 + alpha_n/3 r_n^3 + beta_n/4 r_n^4 ] + lamD sum_i x_i^4
    + 1/2 sum_i pinning_i x_i^2,   r_n = x_{n+1} - x_n.
V'_n(r_n) = k_n r_n + alpha_n r_n^2 + beta_n r_n^3 (force on site n is +V'_n,
on site n+1 is -V'_n).  Bond current J_{n+1/2} = -1/2 <(v_n + v_{n+1}) V'_n(r_n)>.

Forces are inlined (no per-step allocation) for speed.
"""
import numpy as np
from numba import njit


@njit(cache=True, fastmath=True)
def run_trajectory(x0, v0, masses, Tbath, lam, springs, lamD, dt,
                   n_equil, block_len, n_blocks, seed, pinning, alpha, beta):
    """Integrate then block-average in production.

    pinning[i] is an optional on-site harmonic pinning spring kappa_i (force -kappa_i x_i).
    springs[s] are the nearest-neighbour harmonic spring constants between sites s and s+1.
    alpha[s], beta[s] are the cubic / quartic bond coefficients (length N-1).
    Returns: mean_v2[N], mean_J[N-1], block_J[n_blocks], block_v2L, block_v2R, mean_x2[N].
    """
    np.random.seed(seed)
    N = masses.size
    x = x0.copy()
    v = v0.copy()
    invm = 1.0 / masses

    c1 = np.ones(N)
    c2 = np.zeros(N)
    for i in range(N):
        if lam[i] > 0.0:
            g = lam[i] * invm[i]
            c1[i] = np.exp(-g * dt)
            c2[i] = np.sqrt((Tbath[i] * invm[i]) * (1.0 - c1[i] * c1[i]))

    F = np.zeros(N)
    # initial force
    for i in range(N):
        F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
    for n in range(N - 1):
        r = x[n + 1] - x[n]
        f = springs[n] * r + alpha[n] * r * r + beta[n] * r * r * r
        F[n] += f
        F[n + 1] -= f

    # ---- equilibration ----
    for _ in range(n_equil):
        for i in range(N):
            v[i] += 0.5 * dt * F[i] * invm[i]
            x[i] += 0.5 * dt * v[i]
        for i in range(N):
            if lam[i] > 0.0:
                v[i] = c1[i] * v[i] + c2[i] * np.random.normal(0.0, 1.0)
        for i in range(N):
            x[i] += 0.5 * dt * v[i]
        for i in range(N):
            F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
        for n in range(N - 1):
            r = x[n + 1] - x[n]
            f = springs[n] * r + alpha[n] * r * r + beta[n] * r * r * r
            F[n] += f
            F[n + 1] -= f
        for i in range(N):
            v[i] += 0.5 * dt * F[i] * invm[i]

    # ---- production, block averaged ----
    sum_v2 = np.zeros(N)
    sum_x2 = np.zeros(N)
    sum_J = np.zeros(N - 1)
    block_J = np.zeros(n_blocks)
    block_v2L = np.zeros(n_blocks)
    block_v2R = np.zeros(n_blocks)

    for blk in range(n_blocks):
        sJ = 0.0
        svL = 0.0
        svR = 0.0
        for _ in range(block_len):
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]
                x[i] += 0.5 * dt * v[i]
            for i in range(N):
                if lam[i] > 0.0:
                    v[i] = c1[i] * v[i] + c2[i] * np.random.normal(0.0, 1.0)
            for i in range(N):
                x[i] += 0.5 * dt * v[i]
            for i in range(N):
                F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                f = springs[n] * r + alpha[n] * r * r + beta[n] * r * r * r
                F[n] += f
                F[n + 1] -= f
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]

            for i in range(N):
                sum_v2[i] += v[i] * v[i]
                sum_x2[i] += x[i] * x[i]
            jtot = 0.0
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                Vp = springs[n] * r + alpha[n] * r * r + beta[n] * r * r * r
                jb = -0.5 * (v[n] + v[n + 1]) * Vp
                sum_J[n] += jb
                jtot += jb
            sJ += jtot / (N - 1)
            svL += v[0] * v[0]
            svR += v[N - 1] * v[N - 1]
        block_J[blk] = sJ / block_len
        block_v2L[blk] = svL / block_len
        block_v2R[blk] = svR / block_len

    n_prod = block_len * n_blocks
    mean_v2 = sum_v2 / n_prod
    mean_x2 = sum_x2 / n_prod
    mean_J = sum_J / n_prod
    return mean_v2, mean_J, block_J, block_v2L, block_v2R, mean_x2
