"""Edge-state identification for the BISL / SSH chain.

The SSH bulk bands in E are |E| in [|t1-t2|, t1+t2]; the gap is |E| < |t1-t2|.
In omega^2 (E = t1+t2 - w^2) the bulk gap is  w^2 in (2*min(t1,t2), 2*max(t1,t2)).
Any BISL mode with w^2 strictly inside that window is an in-gap (edge) state.
"""
import numpy as np
from models.dynamical_matrix import eigenmodes
from models.ssh import couplings_from_masses
from topology.localization import ipr, localization_length, edge_weight


def gap_window(m1, m2):
    """Return (w2_lo, w2_hi) of the bulk gap for the BISL masses."""
    t1, t2 = couplings_from_masses(m1, m2)
    lo, hi = 2.0 * min(t1, t2), 2.0 * max(t1, t2)
    return lo, hi


def find_edge_modes(masses, tol_frac=0.02, pinning=None, gap_masses=None, springs=None):
    """Identify in-gap modes and characterize them.

    gap_masses: optional (m1, m2) defining the bulk gap when boundary masses are modified.
    Returns list of dicts: index, omega2, omega, ipr, xi_left, xi_right, edge_weight_left,
    edge_weight_right, side.
    """
    w2, U, X = eigenmodes(masses, pinning=pinning, springs=springs)
    m = np.asarray(masses, dtype=float)
    m1 = m[0]
    m2 = m[1] if m.size > 1 else m[0]
    if gap_masses is not None:
        m1, m2 = gap_masses
    lo, hi = gap_window(m1, m2)
    # tolerance: modes strictly inside the gap (with a small margin)
    margin = tol_frac * (hi - lo)
    edge_sites_left = np.arange(0, max(1, m.size // 5))
    edge_sites_right = np.arange(m.size - max(1, m.size // 5), m.size)

    out = []
    for j in range(w2.size):
        wj2 = w2[j]
        if lo + margin < wj2 < hi - margin:
            psi = X[:, j]
            xi_l, _ = localization_length(psi, "left")
            xi_r, _ = localization_length(psi, "right")
            ew_l = edge_weight(psi, edge_sites_left)
            ew_r = edge_weight(psi, edge_sites_right)
            out.append(dict(
                index=int(j), omega2=float(wj2), omega=float(np.sqrt(max(wj2, 0.0))),
                ipr=ipr(psi), xi_left=xi_l, xi_right=xi_r,
                edge_weight_left=ew_l, edge_weight_right=ew_r,
                side="left" if ew_l > ew_r else "right",
            ))
    return out, dict(lo=lo, hi=hi, m1=float(m1), m2=float(m2))
