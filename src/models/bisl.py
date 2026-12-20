"""Binary isotope superlattice (BISL): alternating masses, nearest-neighbour springs k=1.

Conventions verified against Alseiari & Hilke, arXiv:2312.12374 (see MASTERPLAN.md §3).
1-based paper index n:  m_{2n+1} = m1 (odd),  m_{2n} = m2 (even).
0-based array index i (i = n-1): even i -> m1, odd i -> m2.
"""
import numpy as np


def bisl_masses(N, m1, m2):
    """Return length-N alternating mass array. i even -> m1, i odd -> m2."""
    i = np.arange(N)
    return np.where(i % 2 == 0, float(m1), float(m2))


def stiffness_matrix(N, k=1.0, springs=None):
    """Path-graph stiffness matrix; uniform k, or explicit bond springs[0..N-2]."""
    if springs is None:
        springs = np.full(N - 1, float(k))
    springs = np.asarray(springs, dtype=float)
    if springs.size != N - 1:
        raise ValueError("springs must have length N-1")
    K = np.zeros((N, N))
    for s in range(N - 1):
        K[s, s] += springs[s]
        K[s + 1, s + 1] += springs[s]
        K[s, s + 1] = -springs[s]
        K[s + 1, s] = -springs[s]
    return K


def strain_matrix(masses):
    """H_s (N-1 x N-1), paper Eq. 6, 0-based strain sites.

    H_s[s,s]   = -(1/m[s] + 1/m[s+1])
    H_s[s,s-1] =  1/m[s]
    H_s[s,s+1] =  1/m[s+1]
    Eigenvalues equal the BISL dynamical-matrix eigenvalues (the -w^2), minus the
    translation zero mode.
    """
    m = np.asarray(masses, dtype=float)
    N = m.size
    M = N - 1
    H = np.zeros((M, M))
    for s in range(M):
        H[s, s] = -(1.0 / m[s] + 1.0 / m[s + 1])
        if s > 0:
            H[s, s - 1] = 1.0 / m[s]
        if s < M - 1:
            H[s, s + 1] = 1.0 / m[s + 1]
    return H
