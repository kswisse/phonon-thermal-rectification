"""SSH tight-binding chain and the exact BISL<->SSH mapping (paper Eqs. 4-7)."""
import numpy as np
from models.bisl import strain_matrix


def ssh_hamiltonian(n_sites, t1, t2):
    """(n_sites x n_sites) SSH chain, zero diagonal, alternating hoppings t1,t2,t1,..."""
    H = np.zeros((n_sites, n_sites))
    for s in range(n_sites - 1):
        hop = t1 if s % 2 == 0 else t2
        H[s, s + 1] = hop
        H[s + 1, s] = hop
    return H


def couplings_from_masses(m1, m2):
    """Paper Eq. 4: t1 = 1/m2, t2 = 1/m1."""
    return 1.0 / m2, 1.0 / m1


def ssh_from_bisl(masses):
    """Return (t1, t2, H_SSH) via H_SSH = H_s + (t1+t2) I."""
    m = np.asarray(masses, dtype=float)
    t1 = 1.0 / m[1]   # 1/m2 (0-based index 1)
    t2 = 1.0 / m[0]   # 1/m1
    H_s = strain_matrix(m)
    H_ssh = H_s + (t1 + t2) * np.eye(H_s.shape[0])
    return t1, t2, H_ssh


def mapped_energies(omega2, t1, t2):
    """E_j = t1 + t2 - w_j^2 (paper Eq. 6)."""
    return (t1 + t2) - np.asarray(omega2, dtype=float)
