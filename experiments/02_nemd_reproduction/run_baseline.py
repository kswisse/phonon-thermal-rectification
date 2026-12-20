"""Phase II: reproduce the BISL NEMD baseline (Alseiari & Hilke 2023).

Single condition: N=20, T_H=1.5, T_C=0.5, lambda=0.01, lambda_D=0.1, dt=0.05.
Runs topological (m1<m2) and trivial (m1>m2) chains, forward and reverse biases,
over several independent random trajectories, and reports currents + rectification.

Usage (from project root):
    python experiments/02_nemd_reproduction/run_baseline.py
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

N = 20
T_H, T_C = 1.5, 0.5
LAM = 0.01
LAM_D = 0.1
DT = 0.05
N_SEEDS = 8
KW = dict(dt=DT, n_equil=20_000_000, block_len=100_000, n_blocks=120)

RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RAW.mkdir(parents=True, exist_ok=True)
PROC.mkdir(parents=True, exist_ok=True)


def measure(N, m1, m2, T_L, T_R, lam, lamD, n_seeds, seed_base, **kw):
    return run_condition(N, m1, m2, T_L, T_R, lam, lamD,
                         n_seeds=n_seeds, seed_base=seed_base, **kw)


def main():
    t0 = time.time()
    systems = {
        "topological": (0.5, 2.0),   # nu=1, edge on left
        "trivial": (2.0, 0.5),       # nu=0, edge on right
    }
    summary = {}
    raw_rows = []
    for name, (m1, m2) in systems.items():
        # forward: hot left
        fwd = measure(N, m1, m2, T_H, T_C, LAM, LAM_D, N_SEEDS, 100, **KW)
        # reverse: hot right
        rev = measure(N, m1, m2, T_C, T_H, LAM, LAM_D, N_SEEDS, 200, **KW)
        res = rectification(fwd["J"], rev["J"], fwd["se"], rev["se"], dT=T_H - T_C)
        summary[name] = dict(
            J_forward=fwd["J"], J_forward_se=fwd["se"],
            J_reverse=rev["J"], J_reverse_se=rev["se"],
            J_forward_seeds=[float(x) for x in fwd["Js"]],
            J_reverse_seeds=[float(x) for x in rev["Js"]],
            **res,
        )
        for s in range(N_SEEDS):
            raw_rows.append((name, "forward", 100 + s, fwd["Js"][s]))
            raw_rows.append((name, "reverse", 200 + s, rev["Js"][s]))
        print(f"[{name}] J_F={fwd['J']:+.4e}+-{fwd['se']:.1e}  "
              f"J_R={rev['J']:+.4e}+-{rev['se']:.1e}  "
              f"R_s={res['R_s']:+.4f}+-{res['se_R_s']:.4f}  "
              f"R={res['R']:.4f}  G_avg={res['G_avg']:.4e}")

    with open(RAW / "phase2_baseline_raw.csv", "w", encoding="utf-8") as f:
        f.write("system,direction,seed,J_signed\n")
        for r in raw_rows:
            f.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.10e}\n")
    summary["_meta"] = dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                            n_seeds=N_SEEDS, kw=KW, elapsed_s=time.time() - t0)
    (PROC / "phase2_baseline_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"elapsed {time.time()-t0:.1f}s; saved data/raw/phase2_baseline_raw.csv")


if __name__ == "__main__":
    main()
