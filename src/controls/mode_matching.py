"""Mode-matching diagnostics for the trivial boundary-resonance control (Phase III).

Everything here is linear algebra on the harmonic dynamical matrix: in-gap mode
frequency, displacement profile p_n = x_n^2 / sum x^2, IPR, edge weight, localization
length, bath-coupling weight C1 = m_1 X_1^2 (X^T M X = 1), site-1 LDOS split into
acoustic / in-gap / optical bands, and any extra localized modes outside the gap.
"""
import numpy as np
from models.dynamical_matrix import eigenmodes
from topology.edge_modes import gap_window
from topology.localization import ipr as _ipr, localization_length

TOPO_MASSES = (0.5, 2.0)
TRIVIAL_MASSES = (2.0, 0.5)
EDGE_SITES = 4
LOC_THRESH = 0.3


def chain_diagnostics(masses, springs=None, pinning=None, gap_masses=TRIVIAL_MASSES,
                      edge_sites=EDGE_SITES, loc_thresh=LOC_THRESH):
    """Harmonic diagnostics of one chain (BISL masses or uniform-mass springs)."""
    masses = np.asarray(masses, dtype=float)
    N = masses.size
    w2, _, X = eigenmodes(masses, pinning=pinning, springs=springs)
    p = X ** 2
    p = p / p.sum(axis=0, keepdims=True)
    iprs = (p ** 2).sum(axis=0)
    lo, hi = gap_window(*gap_masses)
    ldos1 = masses[0] * X[0, :] ** 2           # site-1 LDOS weights, sum = 1
    ing = [int(j) for j in range(N) if lo < w2[j] < hi]

    modes = []
    for j in ing:
        psi = X[:, j]
        left = float(p[:edge_sites, j].sum())
        right = float(p[-edge_sites:, j].sum())
        side = "left" if left >= right else "right"
        xi, xi_r2 = localization_length(psi, side)
        modes.append(dict(
            index=j, omega2=float(w2[j]), omega=float(np.sqrt(max(w2[j], 0.0))),
            p1=float(p[0, j]), ipr=float(iprs[j]), xi=float(xi), xi_r2=float(xi_r2),
            ew4=left if side == "left" else right, side=side,
            C1=float(masses[0] * X[0, j] ** 2), p=[float(v) for v in p[:, j]],
        ))

    extra = []
    for j in range(N):
        if j in ing or iprs[j] <= loc_thresh:
            continue
        left = float(p[:edge_sites, j].sum())
        right = float(p[-edge_sites:, j].sum())
        extra.append(dict(index=int(j), omega2=float(w2[j]), ipr=float(iprs[j]),
                          p1=float(p[0, j]), pN=float(p[-1, j]),
                          side="left" if left >= right else "right"))

    return dict(
        omega2_all=[float(v) for v in w2],
        max_omega2=float(w2.max()),
        modes=modes, n_in_gap=len(ing),
        gap=dict(lo=float(lo), hi=float(hi)),
        ldos=dict(
            acoustic=float(ldos1[w2 <= lo].sum()),
            gap=float(ldos1[(w2 > lo) & (w2 < hi)].sum()),
            optical=float(ldos1[w2 >= hi].sum()),
        ),
        extra_localized=extra,
        spectrum=dict(omega2=[float(v) for v in w2],
                      ldos1=[float(v) for v in ldos1],
                      p=[float(v) for v in p[0, :]]),
    )


def primary_mode(diag, edge_sites=EDGE_SITES):
    """In-gap mode with the largest edge weight (or None)."""
    if not diag["modes"]:
        return None
    return max(diag["modes"], key=lambda mo: mo["ew4"])


def compare_to_topo(topo_diag, ctrl_diag):
    """Residual mismatch of a control diagnostic relative to the topological reference."""
    t = primary_mode(topo_diag)
    c = primary_mode(ctrl_diag)
    if t is None or c is None:
        return None
    pt, pc = np.asarray(t["p"]), np.asarray(c["p"])
    return dict(
        delta_omega2=c["omega2"] - t["omega2"],
        rel_delta_omega=(c["omega"] - t["omega"]) / t["omega"],
        rel_delta_ipr=(c["ipr"] - t["ipr"]) / t["ipr"],
        delta_xi=c["xi"] - t["xi"],
        delta_ew4=c["ew4"] - t["ew4"],
        delta_p1=c["p1"] - t["p1"],
        delta_C1=c["C1"] - t["C1"],
        profile_l1=float(np.abs(pc - pt).sum()),
        profile_max_abs=float(np.abs(pc - pt).max()),
        worst_site=int(np.argmax(np.abs(pc - pt))),
        gap_weight_delta=ctrl_diag["ldos"]["gap"] - topo_diag["ldos"]["gap"],
        acoustic_weight_delta=ctrl_diag["ldos"]["acoustic"] - topo_diag["ldos"]["acoustic"],
        optical_weight_delta=ctrl_diag["ldos"]["optical"] - topo_diag["ldos"]["optical"],
        n_extra_localized=len(ctrl_diag["extra_localized"]),
        max_omega2_delta=ctrl_diag["max_omega2"] - topo_diag["max_omega2"],
    )


def flat_row(name, diag, mismatch=None):
    """One CSV-friendly row summarising a chain's diagnostics."""
    m = primary_mode(diag)
    row = dict(
        name=name, n_in_gap=diag["n_in_gap"],
        n_extra_localized=len(diag["extra_localized"]),
        max_omega2=diag["max_omega2"],
        ldos_acoustic=diag["ldos"]["acoustic"],
        ldos_gap=diag["ldos"]["gap"],
        ldos_optical=diag["ldos"]["optical"],
    )
    if m is not None:
        row.update(omega2=m["omega2"], omega=m["omega"], p1=m["p1"], ipr=m["ipr"],
                   ew4=m["ew4"], xi=m["xi"], C1=m["C1"], side=m["side"])
    if mismatch is not None:
        row.update({f"mm_{k}": v for k, v in mismatch.items()})
    return row
