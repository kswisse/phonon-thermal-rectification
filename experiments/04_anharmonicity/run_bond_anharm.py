"""Phase IV: on-site quartic vs bond-based anharmonicity (proposal §4.4).

Models (all N=20, T_H=1.5, T_C=0.5, lam=0.01, dt=0.05):
  harmonic      lamD=0, alpha=beta=0                  (reciprocity check)
  onsite        lamD=0.1, alpha=beta=0                (paper model)
  bond_q_0.5    lamD=0, alpha=0, beta=0.5*beta*
  bond_q        lamD=0, alpha=0, beta=beta*           (RMS nonlinear force matched)
  bond_q_2      lamD=0, alpha=0, beta=2*beta*
  bond_cq       lamD=0, alpha=alpha*, beta=beta*      (single-welled cubic+quartic)
where beta*, alpha* come from anharm.normalization.matched_bond_coefficients().

Systems: topological BISL (m1=0.5, m2=2.0) for all models; primary transport-matched
trivial control for harmonic/onsite/bond_q/bond_cq.

Raw per-trajectory currents -> data/raw/phase4_bond_anharm_raw.csv
Processed summaries      -> data/processed/phase4_bond_anharm.json
Figure                   -> figures/fig7_bond_anharmonicity.png
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from anharm.normalization import bond_arrays, matched_bond_coefficients  # noqa: E402
from controls.trivial_boundary import primary_control  # noqa: E402
from dynamics.nemd import run_condition_parallel  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from transport.rectification import rectification  # noqa: E402

N = 20
WORKERS = 8
RAW = ROOT / "data" / "raw" / "phase4_bond_anharm_raw.csv"
PROC = ROOT / "data" / "processed" / "phase4_bond_anharm.json"
FIG = ROOT / "figures" / "fig7_bond_anharmonicity.png"


def systems():
    m, s, p = primary_control(k1=0.75)
    return {
        "topo": dict(masses=bisl_masses(N, 0.5, 2.0), pinning=None, springs=None),
        "primary": dict(masses=m, pinning=p, springs=s),
    }


def model_table():
    c = matched_bond_coefficients(N=N)
    b, a = c["beta"], c["alpha"]
    return {
        "harmonic": dict(lamD=0.0, alpha=0.0, beta=0.0),
        "onsite": dict(lamD=0.1, alpha=0.0, beta=0.0),
        "bond_q_0.5": dict(lamD=0.0, alpha=0.0, beta=0.5 * b),
        "bond_q": dict(lamD=0.0, alpha=0.0, beta=b),
        "bond_q_2": dict(lamD=0.0, alpha=0.0, beta=2.0 * b),
        "bond_cq": dict(lamD=0.0, alpha=a, beta=b),
    }, c


def main():
    t0 = time.time()
    sysd = systems()
    mods, norm = model_table()
    base = dict(T_H=1.5, T_C=0.5, lam=0.01, dt=0.05,
                n_equil=20_000_000, block_len=100_000, n_blocks=120)
    conds = []
    for mname, cfg in mods.items():
        conds.append(dict(name="topo_" + mname, system="topo", model=mname,
                          seeds=24, **cfg, **base))
    for mname in ("harmonic", "onsite", "bond_q", "bond_cq"):
        cfg = mods[mname]
        conds.append(dict(name="primary_" + mname, system="primary", model=mname,
                          seeds=16, **cfg, **base))
    RAW.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "system", "model", "direction", "seed", "J_signed",
                    "J_block_se", "J_bath_L", "J_bath_R", "lamD", "alpha", "beta",
                    "T_L", "T_R", "lam", "dt"])
        f.flush()
        summary = {}
        for ci, cond in enumerate(conds):
            sname = cond["system"]
            sysc = sysd[sname]
            A, B = bond_arrays(N, beta=cond["beta"], alpha=cond["alpha"])
            entry = {}
            for dname, (TL, TR) in (("fwd", (cond["T_H"], cond["T_C"])),
                                    ("rev", (cond["T_C"], cond["T_H"]))):
                seed_base = 700000 + 10000 * ci + (0 if dname == "fwd" else 500)
                kw = dict(dt=cond["dt"], n_equil=cond["n_equil"],
                          block_len=cond["block_len"], n_blocks=cond["n_blocks"],
                          alpha=A, beta=B)
                r = run_condition_parallel(
                    N, 0.5, 2.0, TL, TR, cond["lam"], cond["lamD"],
                    n_seeds=cond["seeds"], seed_base=seed_base, workers=WORKERS,
                    masses=sysc["masses"], pinning=sysc["pinning"],
                    springs=sysc["springs"], **kw)
                entry[dname] = dict(
                    J=float(r["J"]), se=float(r["se"]), Js=[float(v) for v in r["Js"]],
                    T_local=[float(v) for v in r["T_local"]],
                    J_profile=[float(v) for v in r["J_profile"]],
                    J_bath_L=float(r["J_bath_L"]), J_bath_R=float(r["J_bath_R"]),
                )
                for s_i, rep in enumerate(r["reps"]):
                    w.writerow([cond["name"], sname, cond["model"], dname, seed_base + s_i,
                                "%.10e" % rep["J_avg"], "%.6e" % rep["J_se"],
                                "%.6e" % rep["J_bath_L"], "%.6e" % rep["J_bath_R"],
                                cond["lamD"], cond["alpha"], cond["beta"],
                                TL, TR, cond["lam"], cond["dt"]])
                f.flush()
            res = rectification(entry["fwd"]["J"], entry["rev"]["J"],
                                entry["fwd"]["se"], entry["rev"]["se"],
                                dT=cond["T_H"] - cond["T_C"])
            entry.update(res)
            entry.update(system=sname, model=cond["model"], seeds=cond["seeds"],
                         alpha=cond["alpha"], beta=cond["beta"], lamD=cond["lamD"])
            summary[cond["name"]] = entry
            print("%-22s J_F=%+.4e+-%.1e J_R=%+.4e+-%.1e R_s=%+.4f+-%.4f G=%.3e (%.0fs)"
                  % (cond["name"], entry["fwd"]["J"], entry["fwd"]["se"],
                     entry["rev"]["J"], entry["rev"]["se"], res["R_s"], res["se_R_s"],
                     res["G_avg"], time.time() - t0), flush=True)

    meta = dict(N=N, workers=WORKERS, elapsed_s=time.time() - t0,
                base_temperature=1.0, normalization=norm,
                model_configs=mods,
                conditions=[{k: v for k, v in c.items()} for c in conds])
    PROC.write_text(json.dumps(dict(summary=summary, meta=meta), indent=2))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    order = ["harmonic", "onsite", "bond_q_0.5", "bond_q", "bond_q_2", "bond_cq"]
    labels = ["harm", "on-site", "bond q\n0.5x", "bond q\n1x", "bond q\n2x", "bond c+q"]
    ys, ye = [], []
    for mname in order:
        e = summary["topo_" + mname]
        ys.append(e["R_s"] * 1e3)
        ye.append(e["se_R_s"] * 1e3)
    ax.bar(range(len(order)), ys, yerr=ye, capsize=3, color="k")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_ylabel(r"$R_s\ [10^{-3}]$ (topological)")
    ax.set_title("(a) anharmonic form, topological chain")

    ax = axes[0, 1]
    xs = [0.0, 0.5, 1.0, 2.0]
    ys_t, ye_t, ys_p, ye_p = [], [], [], []
    for mname in ("harmonic", "bond_q_0.5", "bond_q", "bond_q_2"):
        e = summary["topo_" + mname]
        ys_t.append(e["R_s"])
        ye_t.append(e["se_R_s"])
    for mname in ("harmonic", "bond_q"):
        e = summary["primary_" + mname]
        ys_p.append(e["R_s"])
        ye_p.append(e["se_R_s"])
    ax.errorbar([0.0, 0.5, 1.0, 2.0], ys_t, yerr=ye_t, marker="o", color="k",
                capsize=3, label="topological")
    ax.errorbar([0.0, 1.0], ys_p, yerr=ye_p, marker="s", color="C3", capsize=3,
                label="primary control")
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xlabel(r"bond quartic strength $\beta/\beta^*$")
    ax.set_ylabel(r"$R_s$")
    ax.set_title("(b) rectification vs bond quartic strength")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 0]
    for key, lab, fmt, col in (("topo_harmonic", "harm", "-o", "0.5"),
                               ("topo_onsite", "on-site", "-s", "k"),
                               ("topo_bond_q", "bond quartic", "--^", "C3"),
                               ("topo_bond_cq", "bond cubic+quartic", ":d", "C0")):
        e = summary[key]
        ax.plot(e["fwd"]["T_local"], fmt, color=col, ms=3, lw=1.2, label=lab)
    ax.set_xlabel("site n")
    ax.set_ylabel(r"$T_n$ (forward bias)")
    ax.set_title("(c) forward temperature profiles")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    for key, lab, fmt, col in (("topo_onsite", "on-site", "-o", "k"),
                               ("topo_bond_q", "bond quartic", "--^", "C3"),
                               ("topo_bond_cq", "bond cubic+quartic", ":d", "C0")):
        e = summary[key]
        ax.plot(e["fwd"]["J_profile"], fmt, color=col, ms=3, lw=1.2,
                label=lab + " fwd")
        ax.plot(e["rev"]["J_profile"], fmt, color=col, ms=3, lw=1.0, alpha=0.5)
    ax.set_xlabel("bond n+1/2")
    ax.set_ylabel("bond current")
    ax.set_title("(d) current uniformity (solid fwd, faint rev)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, dpi=160)
    plt.close(fig)
    print("elapsed %.1fs; saved raw csv, json, %s" % (time.time() - t0, FIG.name))


if __name__ == "__main__":
    main()
