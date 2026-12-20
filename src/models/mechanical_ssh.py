"""Uniform-mass mechanical SSH chain with an exact chiral symmetry (Phase V).

m = 1, alternating nearest-neighbour springs t1, t2, and boundary on-site pinnings
chosen so that every site's diagonal stiffness equals c = t1 + t2.  Then
    D = c I + D_tilde
with D_tilde purely off-diagonal between sublattices, hence
    Gamma D_tilde Gamma^-1 = -D_tilde,  Gamma = diag(+1, -1, +1, ...).

Symmetry-preserving bond disorder reduces individual springs (kappa_i = c - sum of
adjacent springs stays >= 0) and keeps the diagonal constant.  Chiral-breaking
perturbations (random on-site pinning or next-nearest-neighbour springs) are scaled
to the same perturbation Frobenius norm as the symmetry-preserving realisation.
"""
import numpy as np

from models.dynamical_matrix import dynamical_matrix

T1, T2, C_DEFAULT = 0.5, 2.0, 2.5


def ssh_springs(N, t1=T1, t2=T2):
    """Alternating nearest-neighbour springs, bond 0 = t1."""
    return np.array([t1 if i % 2 == 0 else t2 for i in range(N - 1)], dtype=float)


def chiral_pinnings(springs, c=C_DEFAULT):
    """On-site pinnings kappa_i = c - (adjacent springs) so the diagonal equals c."""
    springs = np.asarray(springs, dtype=float)
    kappa = c - np.concatenate(([0.0], springs)) - np.concatenate((springs, [0.0]))
    if np.any(kappa < -1e-12):
        raise ValueError("adjacent springs exceed c; negative pinning required")
    return np.maximum(kappa, 0.0)


def mechanical_ssh(N=19, t1=T1, t2=T2, c=C_DEFAULT):
    """Ordered uniform-mass SSH chain: (masses, springs, pinning)."""
    s = ssh_springs(N, t1, t2)
    return np.ones(N), s, chiral_pinnings(s, c)


def chiral_residual(masses, springs, pinning, c=C_DEFAULT):
    """Max |Gamma (D - cI) Gamma^-1 + (D - cI)| and D for a uniform-mass chain."""
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    N = len(masses)
    gamma = np.where(np.arange(N) % 2 == 0, 1.0, -1.0)
    Dt = D - c * np.eye(N)
    res = gamma[:, None] * Dt * gamma[None, :] + Dt
    return float(np.abs(res).max()), D


def nnn_matrix(N, eta):
    """Stiffness contribution of next-nearest-neighbour springs eta[0..N-3]."""
    eta = np.asarray(eta, dtype=float)
    K = np.zeros((N, N))
    for i, e in enumerate(eta):
        K[i, i] += e
        K[i + 2, i + 2] += e
        K[i, i + 2] -= e
        K[i + 2, i] -= e
    return K


def bond_disorder(N, sigma, rng, t1=T1, t2=T2, c=C_DEFAULT):
    """Symmetry-preserving disorder: t_n -> t_n (1 - sigma u_n), u_n ~ U(0,1)."""
    springs = ssh_springs(N, t1, t2) * (1.0 - sigma * rng.random(N - 1))
    return np.ones(N), springs, chiral_pinnings(springs, c)


def onsite_disorder(N, sigma, rng, t1=T1, t2=T2, c=C_DEFAULT):
    """Chiral-breaking nonnegative random on-site pinning, Frobenius-norm matched.

    Draws an independent bond-disorder direction only to set the target Frobenius norm
    ||Delta D||_F; the returned chain keeps the ordered springs and adds |N(0,1)|
    onsite pinning scaled to that norm.  Nonnegative pinning keeps K positive
    semidefinite (the ordered chain touches omega^2 = 0 at the acoustic band edge).
    """
    _, springs_b, _ = bond_disorder(N, sigma, rng, t1, t2, c)
    s0 = ssh_springs(N, t1, t2)
    d_b = springs_b - s0
    target_sq = 2.0 * float(np.sum(d_b ** 2))       # ||Delta D||_F^2 for off-diagonal d_b
    z = np.abs(rng.standard_normal(N))
    amp = np.sqrt(target_sq / float(np.sum(z ** 2))) if np.sum(z ** 2) > 0 else 0.0
    pin = chiral_pinnings(s0, c) + amp * z
    return np.ones(N), s0, pin


def nnn_disorder(N, sigma, rng, t1=T1, t2=T2, c=C_DEFAULT):
    """Chiral-breaking random next-nearest-neighbour springs, Frobenius-norm matched."""
    _, springs_b, _ = bond_disorder(N, sigma, rng, t1, t2, c)
    d_b = springs_b - ssh_springs(N, t1, t2)
    target = np.sqrt(2.0) * float(np.linalg.norm(d_b))
    z = rng.standard_normal(N - 2)
    eta = z * (target / 2.0) / float(np.linalg.norm(z))
    return np.ones(N), ssh_springs(N, t1, t2), chiral_pinnings(ssh_springs(N, t1, t2), c), eta


def matched_disorder(N, sigma, rng, t1=T1, t2=T2, c=C_DEFAULT):
    """One STS realisation plus onsite and NNN chiral-breaking partners of equal ||Delta D||_F."""
    s0 = ssh_springs(N, t1, t2)
    p0 = chiral_pinnings(s0, c)
    springs = s0 * (1.0 - sigma * rng.random(N - 1))
    pin_sts = chiral_pinnings(springs, c)
    target_sq = 2.0 * float(np.sum((springs - s0) ** 2))   # ||Delta D||_F^2
    z = np.abs(rng.standard_normal(N))
    pin_on = p0 + np.sqrt(target_sq / float(np.sum(z ** 2))) * z
    w = rng.standard_normal(N - 2)
    eta = w * np.sqrt(target_sq) / (2.0 * float(np.linalg.norm(w)))
    return dict(
        sts=(np.ones(N), springs, pin_sts),
        onsite=(np.ones(N), s0, pin_on),
        nnn=(np.ones(N), s0, p0, eta),
        delta_norm=float(np.sqrt(target_sq)),
    )


def perturb_norm(masses, springs, pinning, t1=T1, t2=T2, c=C_DEFAULT):
    """Frobenius norm of Delta D relative to the ordered chain."""
    N = len(masses)
    s0 = ssh_springs(N, t1, t2)
    p0 = chiral_pinnings(s0, c)
    D0 = dynamical_matrix(np.ones(N), springs=s0, pinning=p0)
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    return float(np.linalg.norm(D - D0))


def edge_mode_report(masses, springs, pinning, c=C_DEFAULT, edge_sites=4,
                     window=0.15):
    """Nearest-to-c harmonic mode diagnostics for the uniform-mass SSH chain."""
    w2, X = np.linalg.eigh(dynamical_matrix(masses, springs=springs, pinning=pinning))
    p = X ** 2
    p = p / p.sum(axis=0, keepdims=True)
    j = int(np.argmin(np.abs(w2 - c)))
    pj = p[:, j]
    left = float(pj[:edge_sites].sum())
    right = float(pj[-edge_sites:].sum())
    return dict(
        omega2=float(w2[j]), delta_omega2=float(w2[j] - c),
        p1=float(pj[0]), ipr=float(np.sum(pj ** 2)),
        edge_weight=float(max(left, right)), side="left" if left >= right else "right",
        in_window=bool(abs(w2[j] - c) < window),
        profile=[float(v) for v in pj],
    )


def positive_semidefinite(masses, springs, pinning):
    """True if the dynamical matrix has no negative eigenvalue (tolerance -1e-9)."""
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    return bool(np.linalg.eigvalsh(D).min() > -1e-9)


def bisl_strain_chiral_residual(masses):
    """Best-constant chiral residual of the BISL strain matrix H_s + c I.

    Ordered BISL (constant m1, m2) maps to a chiral SSH Hamiltonian; arbitrary mass
    disorder makes the diagonal of H_s + c I site-dependent and breaks the symmetry.
    """
    from models.bisl import strain_matrix
    Hs = strain_matrix(masses)
    diag = np.diag(Hs)
    c = float(diag.mean())
    residual = float(np.abs(diag - c).max())
    gamma = np.where(np.arange(Hs.shape[0]) % 2 == 0, 1.0, -1.0)
    H = Hs - c * np.eye(Hs.shape[0])
    full = gamma[:, None] * H * gamma[None, :] + H
    return float(np.abs(full).max()), float(2.0 * residual)
