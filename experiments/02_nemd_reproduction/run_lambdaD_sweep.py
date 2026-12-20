"""Phase II: rectify vs anharmonicity (lambda_D) sweep + harmonic limit check.

Reproduces the paper's Fig. 4 trend: R grows with lambda_D, small in magnitude.
lambda_D = 0 is the harmonic (reciprocal) limit: R must vanish within error.

Usage (from project root):
    python experiments/02_nemd_reproduction/run_lambdaD_sweep.py
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dynamics.nemd import run_condition          # noqa: E402
from transport.rectification import rectification  # noqa: E402

N = 20
T_H, T_C = 1.5, 0.5
LAM = 0.01
DT = 0.05
N_SEEDS = 3
KW = dict(dt=DT, n_equil=15_000_000, block_len=100_000, n_blocks=80)
LAM_DS = [0.0, 0.05, 0.1, 0.2, 0.4]

RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"
RAW.mkdir(parents=True, exist_ok=True)
PROC.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    systems = {"topological": (0.5, 2.0), "trivial": (2.0, 0.5)}
    rows = []
    for name, (m1, m2) in systems.items():
        for lamD in LAM_DS:
            fwd = run_condition(N, m1, m2, T_H, T_C, LAM, lamD,
                                n_seeds=N_SEEDS, seed_base=300, **KW)
            rev = run_condition(N, m1, m2, T_C, T_H, LAM, lamD,
                                n_seeds=N_SEEDS, seed_base=400, **KW)
            res = rectification(fwd["J"], rev["J"], fwd["se"], rev["se"], dT=T_H - T_C)
            rows.append(dict(system=name, lamD=lamD,
                             J_F=fwd["J"], J_F_se=fwd["se"],
                             J_R=rev["J"], J_R_se=rev["se"],
                             R_s=res["R_s"], R_s_se=res["se_R_s"], R=res["R"],
                             G_avg=res["G_avg"]))
            print(f"{name:11s} lamD={lamD:4.2f} J_F={fwd['J']:.4e} J_R={rev['J']:.4e} "
                  f"R_s={res['R_s']:+.4f}+-{res['se_R_s']:.4f} R={res['R']:.4f} "
                  f"G_avg={res['G_avg']:.4e}  ({time.time()-t0:.0f}s)")

    with open(RAW / "phase2_lambdaD_sweep.csv", "w", encoding="utf-8") as f:
        keys = ["system", "lamD", "J_F", "J_F_se", "J_R", "J_R_se",
                "R_s", "R_s_se", "R", "G_avg"]
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.10e}" if isinstance(r[k], float) else str(r[k])
                             for k in keys) + "\n")
    (PROC / "phase2_lambdaD_sweep.json").write_text(json.dumps(
        dict(rows=rows, meta=dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, dt=DT,
                                  n_seeds=N_SEEDS, kw=KW, elapsed_s=time.time()-t0)),
        indent=2))

    # ---- Figure: R_s and J_avg vs lambda_D ----
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    colors = {"topological": "C3", "trivial": "C2"}
    for name in systems:
        sub = [r for r in rows if r["system"] == name]
        x = [r["lamD"] for r in sub]
        y = [r["R_s"] for r in sub]
        ye = [r["R_s_se"] for r in sub]
        axes[0].errorbar(x, y, yerr=ye, marker="o", color=colors[name], label=name, capsize=3)
        axes[1].errorbar(x, [r["G_avg"] for r in sub],
                         yerr=[0.5*(r["J_F_se"]+r["J_R_se"])/(T_H-T_C) for r in sub],
                         marker="s", color=colors[name], label=name, capsize=3)
    axes[0].axhline(0, color="0.6", lw=0.8)
    axes[0].set_xlabel(r"$\lambda_D$")
    axes[0].set_ylabel(r"$R_s=(J_F-J_R)/(J_F+J_R)$")
    axes[0].set_title("Rectification vs anharmonicity")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    axes[1].set_xlabel(r"$\lambda_D$")
    axes[1].set_ylabel(r"$G_{avg}$ (kB=1 units)")
    axes[1].set_title("Average conductance vs anharmonicity")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.suptitle(f"N=20, T=1.5/0.5, lambda=0.01, dt=0.05, {N_SEEDS} seeds")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_rectification_vs_lambdaD.png", dpi=160)
    plt.close(fig)
    print("elapsed %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
