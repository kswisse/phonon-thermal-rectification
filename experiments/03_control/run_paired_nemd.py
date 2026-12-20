"""Phase III paired NEMD: topological edge chain vs mode-matched trivial controls.

Main comparison at the paper point (N=20, T_L=1.5, T_R=0.5, lam=0.01, lamD=0.1,
dt=0.05): topological, primary transport-matched control, C1-matched line control,
pure-pinning control.  Sensitivity conditions for topological vs primary control:
lamD = 0 (harmonic reciprocity check), lamD = 0.05/0.2/0.4, dT = 0.5/1.5,
lam = 0.005/0.02, dt = 0.025.

Raw per-trajectory currents -> data/raw/phase3_paired_nemd_raw.csv
Processed summaries   -> data/processed/phase3_paired_nemd.json
Figure                -> figures/fig6_paired_nemd.png
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from controls.trivial_boundary import (TRIVIAL_M1, TRIVIAL_M2, c1_line_m1,  # noqa: E402
                                       family_arrays, primary_control)
from dynamics.nemd import run_condition_parallel  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from transport.rectification import rectification  # noqa: E402

N = 20
RAW = ROOT / "data" / "raw" / "phase3_paired_nemd_raw.csv"
PROC = ROOT / "data" / "processed" / "phase3_paired_nemd.json"
FIG = ROOT / "figures" / "fig6_paired_nemd.png"
WORKERS = 8


def systems():
    m, s, p = primary_control(k1=0.75)
    m2, s2, p2 = family_arrays(c1_line_m1(2.0), 2.0, 1.0)
    m3, s3, p3 = family_arrays(TRIVIAL_M1, 0.5, 1.0)
    return {
        "topo": dict(masses=bisl_masses(N, 0.5, 2.0), pinning=None, springs=None),
        "primary": dict(masses=m, pinning=p, springs=s),
        "c1m2": dict(masses=m2, pinning=p2, springs=s2),
        "pure": dict(masses=m3, pinning=p3, springs=s3),
    }


def conditions():
    base = dict(T_H=1.5, T_C=0.5, lam=0.01, lamD=0.1, dt=0.05,
                n_equil=20_000_000, block_len=100_000, n_blocks=120)
    conds = []
    conds.append(dict(name="main", seeds={"topo": 32, "primary": 32, "c1m2": 16, "pure": 16}, **base))
    conds.append(dict(name="lamD=0", seeds={"topo": 8, "primary": 8},
                      **{**base, "lamD": 0.0}))
    for ld in (0.05, 0.2, 0.4):
        conds.append(dict(name="lamD=%.2f" % ld, seeds={"topo": 16, "primary": 16},
                          **{**base, "lamD": ld}))
    for tag, TH, TC in (("dT=0.5", 1.25, 0.75), ("dT=1.5", 1.75, 0.25)):
        conds.append(dict(name=tag, seeds={"topo": 16, "primary": 16},
                          **{**base, "T_H": TH, "T_C": TC}))
    for lam in (0.005, 0.02):
        conds.append(dict(name="lam=%.3f" % lam, seeds={"topo": 12, "primary": 12},
                          **{**base, "lam": lam}))
    conds.append(dict(name="dt=0.025", seeds={"topo": 8, "primary": 8},
                      **{**base, "dt": 0.025, "n_equil": 40_000_000,
                         "block_len": 200_000, "n_blocks": 120}))
    return conds


def main():
    t0 = time.time()
    sysd = systems()
    conds = conditions()
    RAW.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "system", "direction", "seed", "J_signed", "J_block_se",
                    "J_bath_L", "J_bath_R", "lamD", "T_L", "T_R", "lam", "dt"])
        f.flush()
        summary = {}
        for ci, cond in enumerate(conds):
            cname = cond["name"]
            summary[cname] = {}
            for si, (sname, n_seeds) in enumerate(cond["seeds"].items()):
                sysc = sysd[sname]
                entry = {}
                for dname, (TL, TR) in (("fwd", (cond["T_H"], cond["T_C"])),
                                        ("rev", (cond["T_C"], cond["T_H"]))):
                    seed_base = 100000 + 10000 * ci + 1000 * [k for k in sysd].index(sname) \
                        + (0 if dname == "fwd" else 500)
                    kw = dict(dt=cond["dt"], n_equil=cond["n_equil"],
                              block_len=cond["block_len"], n_blocks=cond["n_blocks"])
                    r = run_condition_parallel(
                        N, 0.5, 2.0, TL, TR, cond["lam"], cond["lamD"],
                        n_seeds=n_seeds, seed_base=seed_base, workers=WORKERS,
                        masses=sysc["masses"], pinning=sysc["pinning"],
                        springs=sysc["springs"], **kw)
                    entry[dname] = dict(J=float(r["J"]), se=float(r["se"]),
                                        Js=[float(v) for v in r["Js"]],
                                        T_local=[float(v) for v in r["T_local"]],
                                        J_profile=[float(v) for v in r["J_profile"]],
                                        J_bath_L=float(r["J_bath_L"]),
                                        J_bath_R=float(r["J_bath_R"]))
                    for s_i, rep in enumerate(r["reps"]):
                        w.writerow([cname, sname, dname, seed_base + s_i,
                                    "%.10e" % rep["J_avg"], "%.6e" % rep["J_se"],
                                    "%.6e" % rep["J_bath_L"], "%.6e" % rep["J_bath_R"],
                                    cond["lamD"], TL, TR, cond["lam"], cond["dt"]])
                    f.flush()
                res = rectification(entry["fwd"]["J"], entry["rev"]["J"],
                                    entry["fwd"]["se"], entry["rev"]["se"],
                                    dT=cond["T_H"] - cond["T_C"])
                entry.update(res)
                summary[cname][sname] = entry
                print("[%s] %-8s J_F=%+.4e+-%.1e J_R=%+.4e+-%.1e R_s=%+.4f+-%.4f "
                      "G=%.3e (%.0fs)" % (
                          cname, sname, entry["fwd"]["J"], entry["fwd"]["se"],
                          entry["rev"]["J"], entry["rev"]["se"], res["R_s"],
                          res["se_R_s"], res["G_avg"], time.time() - t0), flush=True)
            # difference vs topo where available
            if "topo" in summary[cname]:
                for sname in summary[cname]:
                    if sname == "topo":
                        continue
                    a, b = summary[cname]["topo"], summary[cname][sname]
                    dR = a["R_s"] - b["R_s"]
                    sed = float(np.hypot(a["se_R_s"], b["se_R_s"]))
                    summary[cname][sname]["delta_R_vs_topo"] = dict(dR=float(dR), se=sed)
                    print("    deltaR(topo-%s)=%+.4f+-%.4f" % (sname, dR, sed), flush=True)

    meta = dict(N=N, workers=WORKERS, elapsed_s=time.time() - t0,
                conditions=[{k: v for k, v in c.items() if k != "seeds"} for c in conds],
                seeds={c["name"]: c["seeds"] for c in conds})
    PROC.write_text(json.dumps(dict(summary=summary, meta=meta), indent=2))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    names = list(summary["main"].keys())
    vals = [summary["main"][k]["R_s"] for k in names]
    errs = [summary["main"][k]["se_R_s"] for k in names]
    ax.bar(range(len(names)), vals, yerr=errs, capsize=4,
           color=["k", "C3", "C1", "C0"][:len(names)])
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_ylabel(r"$R_s$ (lamD=0.1)")
    ax.set_title("(a) rectification at paper point")

    ax = axes[0, 1]
    lds = [0.0, 0.05, 0.1, 0.2, 0.4]
    for sname, col, mk in (("topo", "k", "o"), ("primary", "C3", "s")):
        ys, ye = [], []
        for ld in lds:
            key = "lamD=0" if ld == 0 else ("main" if abs(ld - 0.1) < 1e-12 else "lamD=%.2f" % ld)
            ys.append(summary[key][sname]["R_s"])
            ye.append(summary[key][sname]["se_R_s"])
        ax.errorbar(lds, ys, yerr=ye, marker=mk, color=col, capsize=3, label=sname)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xlabel(r"$\lambda_D$")
    ax.set_ylabel(r"$R_s$")
    ax.set_title("(b) anharmonicity dependence")
    ax.legend()

    ax = axes[1, 0]
    for sname, col in (("topo", "k"), ("primary", "C3")):
        e = summary["main"][sname]
        ax.plot(e["fwd"]["T_local"], "-o", color=col, ms=3, label=sname + " forward")
        ax.plot(e["rev"]["T_local"], "--s", color=col, ms=3, label=sname + " reverse")
    ax.set_xlabel("site n")
    ax.set_ylabel(r"$T_n = m_n\langle\dot x_n^2\rangle$")
    ax.set_title("(c) steady-state temperature profiles")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    for sname, col in (("topo", "k"), ("primary", "C3")):
        e = summary["main"][sname]
        ax.plot(e["fwd"]["J_profile"], "-o", color=col, ms=3, label=sname + " forward")
        ax.plot(e["rev"]["J_profile"], "--s", color=col, ms=3, label=sname + " reverse")
    ax.set_xlabel("bond n+1/2")
    ax.set_ylabel("bond current")
    ax.set_title("(d) interior current uniformity")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, dpi=160)
    plt.close(fig)
    print("elapsed %.1fs; saved raw csv, summary json, %s" % (time.time() - t0, FIG.name))


if __name__ == "__main__":
    main()
