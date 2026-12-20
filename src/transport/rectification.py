"""Rectification metrics. Always keep raw signed currents; never report R alone."""
import numpy as np


def rectification(J_F, J_R, se_F=0.0, se_R=0.0, dT=1.0):
    """Signed R_s = (J_F - J_R)/(J_F + J_R); R=|R_s|; conductances.

    J_F, J_R may be signed or magnitudes; we take |.| so the metric is the standard
    rectification of heat-current magnitude (forward = hot-left convention).
    Propagates SE by linearisation.
    """
    JF = abs(J_F)
    JR = abs(J_R)
    s = JF + JR
    d = JF - JR
    Rs = d / s if s != 0 else float("nan")
    R = abs(Rs)
    if s != 0:
        dRs_dF = 2.0 * JR / s ** 2
        dRs_dR = -2.0 * JF / s ** 2
        se_Rs = np.sqrt((dRs_dF * se_F) ** 2 + (dRs_dR * se_R) ** 2)
    else:
        se_Rs = float("nan")
    return dict(
        J_F=JF, J_R=JR, R_s=Rs, R=R, se_R_s=float(se_Rs),
        G_F=JF / dT, G_R=JR / dT, G_avg=(JF + JR) / (2.0 * dT),
    )


def delta_R(R_topo, R_triv, se_topo=0.0, se_triv=0.0):
    """Delta R = R_topo - R_triv with combined standard error (independent runs)."""
    return dict(dR=R_topo - R_triv,
                se=np.sqrt(se_topo ** 2 + se_triv ** 2))
