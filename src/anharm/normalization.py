"""Equilibrium-force normalization for bond anharmonicity (Phase IV).

Compares the on-site quartic term U_on = lamD sum_i x_i^4 with bond potentials
    V_n(r) = k_n/2 r^2 + alpha_n/3 r^3 + beta_n/4 r^4,  r = x_{n+1} - x_n
by matching the RMS nonlinear bond force to the RMS on-site nonlinear force in the
harmonic equilibrium ensemble at the mean reservoir temperature T_ref,
    RMS_on   = 4 lamD sqrt( mean_i <x_i^6> ),
    RMS_bond = beta sqrt( mean_n <r_n^6> ).
Harmonic covariance at temperature T: <x x^T> = T K^+, with <r_n^2> = T (K^+_{nn}
+ K^+_{n+1,n+1} - 2 K^+_{n,n+1}); Gaussian sixth moments are 15 <x^2>^3 and 15 <r^2>^3.
"""
import numpy as np

from models.bisl import stiffness_matrix

_LAM_D_PAPER = 0.1
_T_REF = 1.0          # mean of T_H=1.5 and T_C=0.5
_ALPHA_FRACTION = 0.5  # alpha = fraction * 2 sqrt(beta k), keeps V(r) single-welled


def harmonic_covariance(N=20, k=1.0, springs=None):
    """Return per-site variance <x_i^2> and bond-stretch variance <r_n^2> at T=1."""
    K = stiffness_matrix(N, k, springs)
    C = np.linalg.pinv(K, hermitian=True)
    x_var = np.diag(C)
    r_var = x_var[:-1] + x_var[1:] - 2.0 * np.diag(C, 1)
    return x_var, r_var


def matched_bond_coefficients(lamD=_LAM_D_PAPER, T_ref=_T_REF, N=20, k=1.0,
                              springs=None):
    """Return dict(beta, alpha, rms_on, rms_bond_quartic, ...) for the BISL chain."""
    x_var, r_var = harmonic_covariance(N, k, springs)
    x6 = 15.0 * (T_ref * x_var) ** 3
    r6 = 15.0 * (T_ref * r_var) ** 3
    rms_on = 4.0 * lamD * float(np.sqrt(x6.mean()))
    beta = rms_on / float(np.sqrt(r6.mean()))
    alpha = _ALPHA_FRACTION * 2.0 * float(np.sqrt(beta * k))
    rms_q = beta * float(np.sqrt(r6.mean()))
    rms_c = alpha * float(np.sqrt((3.0 * (T_ref * r_var) ** 2).mean()))
    return dict(
        lamD=float(lamD), T_ref=float(T_ref), beta=float(beta), alpha=float(alpha),
        rms_on_quartic=rms_on, rms_bond_quartic=rms_q, rms_bond_cubic=rms_c,
        single_well=bool(alpha * alpha < 4.0 * beta * k),
        x_var_mean=float(x_var.mean()), r_var_mean=float(r_var.mean()),
    )


def bond_arrays(N, beta=0.0, alpha=0.0):
    """Length-(N-1) coefficient arrays; scalar or array inputs broadcast."""
    a = np.broadcast_to(np.asarray(alpha, dtype=float), (N - 1,)).copy()
    b = np.broadcast_to(np.asarray(beta, dtype=float), (N - 1,)).copy()
    return a, b
