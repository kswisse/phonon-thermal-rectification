"""Phase IV diagnostic: spatial mismatch of the global RMS-force normalization.

`anharm.normalization.matched_bond_coefficients` matches the *mean* RMS nonlinear force
over sites/bonds in the harmonic equilibrium ensemble at T_ref=1. It does not match the
local nonlinear force at the boundary. This script records the local RMS on-site quartic
force (4 lamD |x|^3) and bond quartic force (beta |r|^3) for the topological chain and the
primary trivial control, so the residual mismatch can be reported honestly.

Output: data/processed/phase4_local_force_mismatch.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from anharm.normalization import matched_bond_coefficients  # noqa: E402
from controls.trivial_boundary import primary_control  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from models.dynamical_matrix import dynamical_matrix  # noqa: E402

N = 20
LAM_D = 0.1


def local_rms(masses, springs, pinning, beta, T_ref=1.0):
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    K = np.sqrt(masses)[:, None] * D * np.sqrt(masses)[None, :]
    C = T_ref * np.linalg.pinv(K, hermitian=True)
    x_var = np.diag(C)
    r_var = x_var[:-1] + x_var[1:] - 2.0 * np.diag(C, 1)
    rms_on = 4.0 * LAM_D * np.sqrt(15.0) * x_var ** 1.5
    rms_bond = beta * np.sqrt(15.0) * r_var ** 1.5
    return dict(
        x_var=[float(v) for v in x_var], r_var=[float(v) for v in r_var],
        rms_onsite=[float(v) for v in rms_on],
        rms_bond_quartic=[float(v) for v in rms_bond],
        onsite_boundary_over_mean=float(rms_on[0] / rms_on.mean()),
        bond_boundary_over_mean=float(rms_bond[0] / rms_bond.mean()),
        onsite_mean=float(rms_on.mean()), bond_mean=float(rms_bond.mean()),
    )


def main():
    c = matched_bond_coefficients(N=N)
    beta = c["beta"]
    m_ctl, s_ctl, p_ctl = primary_control(k1=0.75)
    systems = {
        "topological": local_rms(bisl_masses(N, 0.5, 2.0), np.ones(N - 1),
                                 np.zeros(N), beta),
        "primary_control": local_rms(m_ctl, s_ctl, p_ctl, beta),
    }
    out = dict(lamD=LAM_D, beta=beta, T_ref=1.0,
               normalization="mean RMS nonlinear force matched at T_ref; local boundary force NOT matched",
               systems=systems)
    PROC = ROOT / "data" / "processed" / "phase4_local_force_mismatch.json"
    PROC.write_text(json.dumps(out, indent=2))
    for name, s in systems.items():
        print("%-16s on-site boundary/mean %.2f  bond boundary/mean %.2f  (means %.2f / %.2f)"
              % (name, s["onsite_boundary_over_mean"], s["bond_boundary_over_mean"],
                 s["onsite_mean"], s["bond_mean"]))


if __name__ == "__main__":
    main()
