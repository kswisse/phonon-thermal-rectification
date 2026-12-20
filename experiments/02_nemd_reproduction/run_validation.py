"""Phase II validation checks: timestep convergence, equal-T reciprocity, linear response.

Usage (from project root):
    python experiments/02_nemd_reproduction/run_validation.py
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dynamics.nemd import run_condition          # noqa: E402
from transport.rectification import rectification  # noqa: E402

N, LAM, LAM_D = 20, 0.01, 0.1
PROC = ROOT / "data" / "processed"
PROC.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    out = {}

    # 1) timestep convergence: dt=0.05 vs 0.025, topological forward, 2 seeds
    dt_res = {}
    for dt, ne, nb in [(0.05, 15_000_000, 80), (0.025, 30_000_000, 80)]:
        r = run_condition(N, 0.5, 2.0, 1.5, 0.5, LAM, LAM_D, n_seeds=2, seed_base=500,
                          dt=dt, n_equil=ne, block_len=100_000, n_blocks=nb)
        dt_res[str(dt)] = dict(J=r["J"], se=r["se"])
        print(f"[timestep] dt={dt}: J={r['J']:.4e} +- {r['se']:.1e}")
    out["timestep"] = dt_res

    # 2) equal-temperature (T_L=T_R=1): current ~ 0, forward=reverse
    eq = run_condition(N, 0.5, 2.0, 1.0, 1.0, LAM, LAM_D, n_seeds=3, seed_base=600,
                       dt=0.05, n_equil=15_000_000, block_len=100_000, n_blocks=80)
    out["equal_T"] = dict(J=eq["J"], se=eq["se"])
    print(f"[equal-T] J={eq['J']:.4e} +- {eq['se']:.1e} (expect 0)")

    # 3) linear response: R at DeltaT=1.0 vs DeltaT=0.4 (same seeds), topological
    lr = {}
    for T_H, T_C in [(1.5, 0.5), (1.2, 0.8)]:
        fwd = run_condition(N, 0.5, 2.0, T_H, T_C, LAM, LAM_D, n_seeds=4, seed_base=700,
                            dt=0.05, n_equil=15_000_000, block_len=100_000, n_blocks=80)
        rev = run_condition(N, 0.5, 2.0, T_C, T_H, LAM, LAM_D, n_seeds=4, seed_base=800,
                            dt=0.05, n_equil=15_000_000, block_len=100_000, n_blocks=80)
        res = rectification(fwd["J"], rev["J"], fwd["se"], rev["se"], dT=T_H - T_C)
        lr[f"{T_H}-{T_C}"] = dict(dT=T_H - T_C, R_s=res["R_s"], se=res["se_R_s"],
                                  J_F=fwd["J"], J_R=rev["J"])
        print(f"[linresp] dT={T_H-T_C:.2f}: R_s={res['R_s']:+.4f} +- {res['se_R_s']:.4f}")
    out["linear_response"] = lr

    out["_meta"] = dict(N=N, lam=LAM, lamD=LAM_D, elapsed_s=time.time() - t0)
    (PROC / "phase2_validation.json").write_text(json.dumps(out, indent=2))
    print(f"elapsed {time.time()-t0:.0f}s; saved phase2_validation.json")


if __name__ == "__main__":
    main()
