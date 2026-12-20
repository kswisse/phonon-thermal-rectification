"""Localization diagnostics: IPR, participation ratio, localization length, edge weight."""
import numpy as np


def ipr(psi):
    """Inverse participation ratio: sum|psi|^4 / (sum|psi|^2)^2."""
    p = np.abs(psi) ** 2
    return float(np.sum(p ** 2) / np.sum(p) ** 2)


def participation_ratio(psi):
    """PR = 1/IPR (effective number of sites)."""
    return 1.0 / ipr(psi)


def localization_length(psi, boundary="left", frac=0.9):
    """Estimate decay length xi from |psi_n| ~ exp(-d_n/xi).

    Fits log|psi| against distance from the peak toward the far side, using the
    contiguous run of the largest `frac` fraction of the weight around the peak.
    Returns (xi, r2) of the log-linear fit; xi=inf if the fit is degenerate.
    """
    a = np.abs(psi)
    a = a / a.max()
    n = a.size
    peak = int(np.argmax(a))
    # distances measured away from the boundary, from the peak
    if boundary == "left":
        d = np.arange(n) - peak
        side = slice(peak, n)
    else:
        d = peak - np.arange(n)
        side = slice(0, peak + 1)
    idx = np.arange(n)[side]
    amp = a[side]
    # keep points above 1e-6 of peak, contiguous from the peak
    keep = amp > 1e-6
    if keep.sum() < 3:
        return np.inf, 0.0
    dd = d[side][keep].astype(float)
    yy = np.log(amp[keep])
    A = np.vstack([dd, np.ones_like(dd)]).T
    coef, res, *_ = np.linalg.lstsq(A, yy, rcond=None)
    slope = coef[0]
    if slope >= 0:
        return np.inf, 0.0
    xi = -1.0 / slope
    yyhat = A @ coef
    ss_res = np.sum((yy - yyhat) ** 2)
    ss_tot = np.sum((yy - yy.mean()) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return float(xi), float(r2)


def edge_weight(psi, edge_sites):
    """Fraction of |psi|^2 weight on the given boundary sites."""
    p = np.abs(psi) ** 2
    return float(np.sum(p[edge_sites]) / np.sum(p))
