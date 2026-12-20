"""Mass-weighted dynamical matrix D = M^{-1/2} K M^{-1/2}; D u = w^2 u, x = M^{-1/2} u."""
import numpy as np
from models.bisl import stiffness_matrix


def dynamical_matrix(masses, k=1.0, pinning=None, springs=None):
    """Mass-weighted dynamical matrix; optional on-site pinning kappa_i adds diag(kappa_i) to K."""
    m = np.asarray(masses, dtype=float)
    N = m.size
    K = stiffness_matrix(N, k, springs)
    if pinning is not None:
        K = K + np.diag(np.asarray(pinning, dtype=float))
    s = 1.0 / np.sqrt(m)
    return (s[:, None] * K) * s[None, :]


def eigenmodes(masses, k=1.0, pinning=None, springs=None):
    """Return (omega2 ascending, U) with U[:,j] mass-weighted, and physical X[:,j]=M^{-1/2}U[:,j]."""
    D = dynamical_matrix(masses, k, pinning, springs)
    w2, U = np.linalg.eigh(D)          # ascending
    X = U / np.sqrt(np.asarray(masses, dtype=float))[:, None]
    return w2, U, X
