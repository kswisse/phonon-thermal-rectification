"""Trivial-bulk boundary-resonance control (Phase III).

Trivial BISL bulk: m1=2.0, m2=0.5 -> bulk winding nu=0, same bulk bands/gap as the
topological chain (gap in omega^2: 1..4).  The family modifies the first two masses
(m1', m2'), the first bond spring k1, and adds on-site pinnings kappa_1, kappa_2 on the
first two sites.  At omega^2 = 2.5 the bulk decaying solution is (x_2 = 1)
    x = [u, 1, -1/4, -1/4, 1/16, 1/16, ...]
and the boundary equations stay satisfied for every (m1', m2', k1) when
    kappa_1 = 2.5 m1' - k1 (u-1)/u
    kappa_2 = 2.5 m2' - 1.25 + k1 (u-1).
So the mode profile is fixed by u alone; the masses reweight the contact coupling
C1 = m1 X1^2 and the local spectral weight.  A pinning kappa_R on the last site
pushes the trivial chain's intrinsic right zero mode into the upper band, leaving
exactly one in-gap mode (the engineered left resonance).
"""
import numpy as np
from models.bisl import bisl_masses
from topology.localization import localization_length

TRIVIAL_M1, TRIVIAL_M2 = 2.0, 0.5
TOPO_M1, TOPO_M2 = 0.5, 2.0
KAPPA_RIGHT = 1.0
EDGE_SITES = 4          # first 4 = 20% of N=20, same convention as find_edge_modes
OMEGA2_EDGE = 2.5       # t1 + t2 = 1/m2 + 1/m1 for the reference masses
U_STAR = 2.8838059241751437   # u minimising p1 + IPR mismatch of the profile


def c1_matched_m2(m1p, u=U_STAR):
    """m2' giving C1 = 0.750 (topological value) for a given m1' at profile parameter u."""
    return (m1p * u * u - 0.5) / 3.0


def c1_line_m1(m2p, u=U_STAR):
    """Smallest m1' on the C1=0.750 line for a given m2'."""
    return (3.0 * m2p + 0.5) / (u * u)


def family_arrays(m1p=TOPO_M1, m2p=None, k1=1.0, kappa_right=KAPPA_RIGHT, N=20,
                  u=U_STAR):
    """Return (masses, springs, pinning) for the boundary-resonance control family.

    m2p=None keeps the trivial bulk mass 0.5 (pure-pinning control when m1p=2.0, k1=1).
    """
    m = bisl_masses(N, TRIVIAL_M1, TRIVIAL_M2)
    m[0] = float(m1p)
    if m2p is not None:
        m[1] = float(m2p)
    springs = np.ones(N - 1)
    springs[0] = float(k1)
    pin = np.zeros(N)
    pin[0] = OMEGA2_EDGE * m[0] - k1 * (u - 1.0) / u
    pin[1] = OMEGA2_EDGE * m[1] - 1.25 + k1 * (u - 1.0)
    if kappa_right is not None:
        pin[-1] = float(kappa_right)
    return m, springs, pin


def primary_control(N=20, m1p=TOPO_M1, k1=0.75, kappa_right=KAPPA_RIGHT, u=U_STAR):
    """Transport-matched control: terminal mass, C1, p1 and harmonic G matched to topo."""
    m2p = c1_matched_m2(m1p, u)
    return family_arrays(m1p, m2p, k1, kappa_right, N, u)


def boundary_pinnings(r, N=20, kappa_right=KAPPA_RIGHT):
    """Pure-pinning special case: trivial masses, amplitude ratio x1/x2 = r."""
    _, _, pin = family_arrays(TRIVIAL_M1, None, 1.0, kappa_right, N, u=r)
    return pin


def control_masses(N=20, m1p=TRIVIAL_M1, m2p=None):
    m = bisl_masses(N, TRIVIAL_M1, TRIVIAL_M2)
    m[0] = float(m1p)
    if m2p is not None:
        m[1] = float(m2p)
    return m


def left_resonance(masses, pinning, edge_sites=EDGE_SITES, springs=None):
    """Describe the left-localized in-gap mode of a (defected) trivial chain."""
    from controls.mode_matching import chain_diagnostics
    d = chain_diagnostics(masses, springs=springs, pinning=pinning,
                          gap_masses=(TRIVIAL_M1, TRIVIAL_M2), edge_sites=edge_sites)
    if not d["modes"]:
        return None
    m = max(d["modes"], key=lambda mo: mo["ew4"])
    p = np.asarray(m["p"])
    return dict(
        omega2=m["omega2"], omega=float(np.sqrt(max(m["omega2"], 0.0))),
        ipr=m["ipr"], xi=m["xi"], xi_r2=m["xi_r2"],
        edge_weight=m["ew4"], contact_weight=m["p1"],
        profile=[float(v) for v in p], n_in_gap=d["n_in_gap"],
        side=m["side"], gap=d["gap"], C1=m["C1"],
    )


def topological_reference(N=20, edge_sites=EDGE_SITES):
    """Diagnostics of the topological (m1=0.5, m2=2) left edge mode."""
    from controls.mode_matching import chain_diagnostics
    masses = bisl_masses(N, TOPO_M1, TOPO_M2)
    d = chain_diagnostics(masses, gap_masses=(TOPO_M1, TOPO_M2), edge_sites=edge_sites)
    m = max(d["modes"], key=lambda mo: mo["ew4"])
    return dict(
        omega2=m["omega2"], omega=float(np.sqrt(max(m["omega2"], 0.0))),
        ipr=m["ipr"], xi=m["xi"], xi_r2=m["xi_r2"],
        edge_weight=m["ew4"], contact_weight=m["p1"],
        profile=[float(v) for v in m["p"]], n_in_gap=d["n_in_gap"],
        side=m["side"], gap=d["gap"], C1=m["C1"],
    )


def mismatch_metrics(topo, ctrl):
    """Residual mismatch of the control relative to the topological reference."""
    pt = np.asarray(topo["profile"])
    pc = np.asarray(ctrl["profile"])
    return dict(
        delta_omega2=ctrl["omega2"] - topo["omega2"],
        rel_delta_omega=(ctrl["omega"] - topo["omega"]) / topo["omega"],
        rel_delta_ipr=(ctrl["ipr"] - topo["ipr"]) / topo["ipr"],
        delta_xi=ctrl["xi"] - topo["xi"],
        delta_edge_weight=ctrl["edge_weight"] - topo["edge_weight"],
        delta_contact_weight=ctrl["contact_weight"] - topo["contact_weight"],
        delta_C1=ctrl["C1"] - topo["C1"],
        profile_l1=float(np.abs(pc - pt).sum()),
        profile_max_abs=float(np.abs(pc - pt).max()),
        worst_profile_site=int(np.argmax(np.abs(pc - pt))),
    )


def optimize_control(N=20, edge_sites=EDGE_SITES, r_bounds=(1.1, 6.0)):
    """Choose u to minimise relative mismatch in contact weight and IPR (pure pinning)."""
    from scipy.optimize import minimize_scalar
    topo = topological_reference(N, edge_sites)

    def obj(u):
        c = left_resonance(control_masses(N), boundary_pinnings(u, N), edge_sites)
        if c is None or c["n_in_gap"] != 1:
            return 1e6
        return ((c["contact_weight"] - topo["contact_weight"]) / topo["contact_weight"]) ** 2 \
            + ((c["ipr"] - topo["ipr"]) / topo["ipr"]) ** 2

    res = minimize_scalar(obj, bounds=r_bounds, method="bounded",
                          options=dict(xatol=1e-10))
    u = float(res.x)
    pin = boundary_pinnings(u, N)
    ctrl = left_resonance(control_masses(N), pin, edge_sites)
    mm = mismatch_metrics(topo, ctrl)
    return dict(r=u, pinning=[float(v) for v in pin], **mm)
