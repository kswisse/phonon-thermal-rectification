"""Phase III exploration: which trivial-bulk boundary defect gives a fair control?

For a trivial bulk [2, 0.5, 2, 0.5, ...] the decaying in-gap solution at omega^2 = 2.5
has the profile x = [u, 1, -1/4, -1/4, 1/16, 1/16, ...] (x_2 = 1).  With local
modifications of the first two masses (m1', m2') and on-site pinnings (kappa_1, kappa_2),
the boundary equations give

    kappa_1 = 2.5 m1' - (u-1)/u
    kappa_2 = 2.5 m2' - 1.25 + (u-1)

so every (m1', m2') point has the same mode profile at fixed u; only the local dynamics
(contact spectral weight, harmonic conductance) changes.  This script compares candidates
on mode metrics, site-1 LDOS by frequency band, and harmonic (lamD=0) NEMD current.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dynamics.nemd import run_nemd                       # noqa: E402
from models.bisl import bisl_masses                      # noqa: E402
from models.dynamical_matrix import eigenmodes           # noqa: E402
from topology.edge_modes import gap_window               # noqa: E402
from topology.localization import ipr, localization_length  # noqa: E402

N = 20
U = 2.8838059241751437          # profile parameter r* from optimize_control()
GAP_MASSES = (2.0, 0.5)          # trivial bulk defines the gap (1, 4)
EDGE = 4


def mode_and_ldos(masses, pin):
    w2, _, X = eigenmodes(masses, pinning=pin)
    p = X ** 2
    p = p / p.sum(axis=0, keepdims=True)
    lo, hi = gap_window(*GAP_MASSES)
    ing = [j for j in range(N) if lo < w2[j] < hi]
    # choose in-gap mode with most weight in first 4 sites (if any)
    modes = []
    for j in ing:
        psi = X[:, j]
        xi, _ = localization_length(psi, "left")
        modes.append(dict(j=j, w2=float(w2[j]), p=np.round(p[:, j], 6),
                          p1=float(p[0, j]), ipr=float(ipr(psi)), xi=float(xi),
                          ew4=float(p[:EDGE, j].sum()),
                          side=("left" if p[:EDGE, j].sum() > p[-EDGE:, j].sum() else "right")))
    ldos = masses[0] * X[0, :] ** 2          # weights at site 1, sum = 1
    band_w = dict(
        acoustic=float(ldos[w2 <= lo].sum()),
        gap=float(ldos[(w2 > lo) & (w2 < hi)].sum()),
        optical=float(ldos[w2 >= hi].sum()),
    )
    return modes, band_w


def candidate_list():
    def pin2(k1, k2, kr=1.0):
        v = np.zeros(N)
        v[0], v[1], v[-1] = k1, k2, kr
        return v

    cands = {}
    # references (unmodified chains)
    m_topo = bisl_masses(N, 0.5, 2.0)
    m_triv = bisl_masses(N, 2.0, 0.5)
    cands["topo_ref"] = (m_topo, None)
    cands["triv_mirror"] = (m_triv, None)
    # pinning-only family (masses unchanged)
    k1 = 4.0 + 1.0 / U
    k2 = U - 1.0
    cands["pin_m1=2"] = (m_triv, pin2(k1, k2))
    cands["pin_r1"] = (m_triv, pin2(5.0, 0.0))
    # mass + pinning family (same mode profile)
    for m1p, m2p in [(0.5, 0.5), (0.26, 0.5), (1.0, 0.5), (0.5, 0.25),
                     (0.5, 2.0), (0.3, 0.2), (0.2613, 0.5)]:
        m = m_triv.copy()
        m[0], m[1] = m1p, m2p
        kk1 = 2.5 * m1p - (U - 1.0) / U
        kk2 = 2.5 * m2p - 1.25 + (U - 1.0)
        cands[f"m={m1p},{m2p}"] = (m, pin2(kk1, kk2))
    return cands


def main():
    t0 = time.time()
    out = {}
    for name, (m, pin) in candidate_list().items():
        modes, band_w = mode_and_ldos(m, pin)
        row = dict(masses=[float(x) for x in m[:4]], pin_first=[float(x) for x in
                   (pin[:2] if pin is not None else [0.0, 0.0])],
                   ldos_bands=band_w, n_in_gap=len(modes))
        for mo in modes:
            mo = dict(mo)
            mo.pop("p")
            row.setdefault("modes", []).append(mo)
        out[name] = row
        s = " ".join(f"w2={mo['w2']:.4f} p1={mo['p1']:.4f} ipr={mo['ipr']:.4f} ew4={mo['ew4']:.4f} {mo['side']}"
                     for mo in modes)
        print(f"{name:16s} LDOS(ac/gap/op)={band_w['acoustic']:.3f}/{band_w['gap']:.3f}/{band_w['optical']:.3f} | {s}")

    # harmonic conductance screening
    print("\nharmonic NEMD (lamD=0), T_L=1.5 T_R=0.5:")
    kw = dict(dt=0.05, n_equil=5_000_000, block_len=100_000, n_blocks=30, seed=1)
    for name, (m, pin) in candidate_list().items():
        m1, m2 = (m[0], m[1]) if np.allclose(m, bisl_masses(N, m[0], m[1])) else (2.0, 0.5)
        r = run_nemd(N, 2.0, 0.5, 1.5, 0.5, 0.01, 0.0, masses=m, pinning=pin, **kw)
        out[name]["J_harmonic"] = r["J_avg"]
        out[name]["T_profile_ends"] = [float(r["T_local"][0]), float(r["T_local"][2]),
                                       float(r["T_local"][N // 2]), float(r["T_local"][-1])]
        print(f"{name:16s} J_harm={r['J_avg']:+.4e}  T[0,2,10,19]="
              f"{np.round([r['T_local'][0], r['T_local'][2], r['T_local'][N//2], r['T_local'][-1]], 3)}")

    (ROOT / "data" / "processed" / "phase3_explore_controls.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
