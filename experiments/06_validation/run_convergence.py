"""Phase VI: statistical validation, convergence and bootstrap confidence intervals.

Runs additional long/equilibration NEMD trajectories with saved block series for the
topological chain and primary trivial control, analyses block averaging, steady-state
drift, current uniformity and reservoir energy balance, compares timestep / averaging
interval / equilibration, and bootstraps R_s and Delta R from the Phase III raw data.

Outputs:
  data/processed/phase6_convergence.json
  figures/fig9_convergence.png
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from controls.trivial_boundary import primary_control  # noqa: E402
from dynamics.sweep import run_tasks  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from transport.rectification import rectification  # noqa: E402

N = 20
T_H, T_C = 1.5, 0.5
LAM, LAM_D, DT = 0.01, 0.1, 0.05
WORKERS = 8
PHASE3_JSON = ROOT / "data" / "processed" / "phase3_paired_nemd.json"
PHASE3_RAW = ROOT / "data" / "raw" / "phase3_paired_nemd_raw.csv"
PHASE2_VAL = ROOT / "data" / "processed" / "phase2_validation.json"
PROC = ROOT / "data" / "processed" / "phase6_convergence.json"
FIG = ROOT / "figures" / "fig9_convergence.png"


def systems():
    m, s, p = primary_control(k1=0.75)
    return {
        "topo": dict(masses=bisl_masses(N, 0.5, 2.0), pinning=None, springs=None),
        "primary": dict(masses=m, pinning=p, springs=s),
    }


def block_stats(block_rows):
    """Statistics of a (n_trajectories, n_blocks) block-current array."""
    B = np.asarray(block_rows, dtype=float)
    n_traj, n_blocks = B.shape
    seed_means = B.mean(axis=1)
    J = float(seed_means.mean())
    se_seed = float(seed_means.std(ddof=1) / np.sqrt(n_traj))
    se_block_each = B.std(axis=1, ddof=1) / np.sqrt(n_blocks)
    se_block = float(se_block_each.mean())
    # lag-1 autocorrelation of block series
    ac = []
    for row in B:
        r = row - row.mean()
        denom = float(np.dot(r, r))
        ac.append(float(np.dot(r[:-1], r[1:]) / denom) if denom > 0 else 0.0)
    # split-half drift: second half minus first half
    h = n_blocks // 2
    drift = B[:, h:].mean(axis=1) - B[:, :h].mean(axis=1)
    # reblocking SE: merge adjacent blocks in groups of m
    reblock = {}
    for m in (1, 2, 4, 8):
        if n_blocks % m:
            continue
        R = B.reshape(n_traj, n_blocks // m, m).mean(axis=2)
        reblock[str(m)] = float(np.mean(R.std(axis=1, ddof=1) / np.sqrt(n_blocks // m)))
    return dict(
        n_trajectories=int(n_traj), n_blocks=int(n_blocks),
        J=J, se_seed=se_seed, se_block=se_block,
        mean_abs_bath_L=float("nan"), mean_block_J=list(B.mean(axis=0)),
        lag1_mean=float(np.mean(ac)), lag1_std=float(np.std(ac, ddof=1)),
        drift_mean=float(drift.mean()), drift_se=float(drift.std(ddof=1) / np.sqrt(n_traj)),
        drift_t=float(drift.mean() / (drift.std(ddof=1) / np.sqrt(n_traj))),
        se_reblocked=reblock,
        block_autocorr=ac,
    )


def main():
    t0 = time.time()
    sysd = systems()
    # conditions: (tag, n_equil, block_len, n_blocks, seed_base, fwd_rev)
    cond_defs = {
        "main": dict(n_equil=20_000_000, block_len=100_000, n_blocks=120, seed_base=600000),
        "long": dict(n_equil=20_000_000, block_len=100_000, n_blocks=240, seed_base=610000),
        "equil4": dict(n_equil=40_000_000, block_len=100_000, n_blocks=120, seed_base=620000),
    }
    tasks = []
    for cname, cfg in cond_defs.items():
        for sname, sc in sysd.items():
            for direction, (TL, TR) in (("fwd", (T_H, T_C)), ("rev", (T_C, T_H))):
                off = 0 if direction == "fwd" else 500
                for k in range(4):
                    tasks.append(dict(
                        N=N, m1=0.5, m2=2.0, T_L=TL, T_R=TR, lam=LAM, lamD=LAM_D,
                        seed=cfg["seed_base"] + off + k,
                        kw=dict(dt=DT, n_equil=cfg["n_equil"], block_len=cfg["block_len"],
                                n_blocks=cfg["n_blocks"]),
                        masses=sc["masses"], springs=sc["springs"], pinning=sc["pinning"],
                        condition=cname, system=sname, direction=direction,
                    ))
    print("running %d convergence trajectories..." % len(tasks), flush=True)
    results = run_tasks(tasks, workers=WORKERS)
    print("trajectories done in %.0fs" % (time.time() - t0), flush=True)

    # ---- save raw per-trajectory currents + block series ----
    RAW = ROOT / "data" / "raw" / "phase6_convergence_raw.csv"
    RAW.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW, "w", newline="", encoding="utf-8") as f:
        wcsv = csv.writer(f)
        wcsv.writerow(["condition", "system", "direction", "seed", "J_signed",
                       "J_block_se", "J_bath_L", "J_bath_R", "block_J"])
        for r in results:
            wcsv.writerow([r["condition"], r["system"], r["direction"], r["seed"],
                           "%.10e" % r["J_avg"], "%.6e" % r["J_se"],
                           "%.6e" % r["J_bath_L"], "%.6e" % r["J_bath_R"],
                           " ".join("%.8e" % v for v in r["block_J"])])

    # ---- per-condition block series stats ----
    conv = {"conditions": {}}
    for cname in cond_defs:
        conv["conditions"][cname] = {}
        for sname in sysd:
            conv["conditions"][cname][sname] = {}
            for direction in ("fwd", "rev"):
                rows = [r for r in results if r["condition"] == cname
                        and r["system"] == sname and r["direction"] == direction]
                st = block_stats([r["block_J"] for r in rows])
                st["J_bath_L"] = float(np.mean([r["J_bath_L"] for r in rows]))
                st["J_bath_R"] = float(np.mean([r["J_bath_R"] for r in rows]))
                st.pop("mean_abs_bath_L", None)
                # interior bond currents: mean profile and relative deviation
                prof = np.mean([r["J_profile"] for r in rows], axis=0)
                interior = prof[1:-1]
                st["J_profile"] = [float(v) for v in prof]
                st["interior_relative_std"] = float(interior.std() / abs(interior.mean()))
                st["T_local"] = [float(v) for v in
                                 np.mean([r["T_local"] for r in rows], axis=0)]
                conv["conditions"][cname][sname][direction] = st

    # ---- comparisons: averaging interval (long vs main), equilibration (equil4 vs main) ----
    comp = {}
    for sname in sysd:
        for direction in ("fwd", "rev"):
            for key, cname in (("averaging_interval", "long"), ("equilibration", "equil4")):
                a = conv["conditions"]["main"][sname][direction]
                b = conv["conditions"][cname][sname][direction]
                dJ = b["J"] - a["J"]
                se = float(np.hypot(a["se_seed"], b["se_seed"]))
                comp.setdefault(key, {}).setdefault(sname, {})[direction] = dict(
                    J_main=a["J"], J_alt=b["J"], delta=dJ, se=se, z=(dJ / se if se else 0.0)
                )

        # bath energy balance and steady-state drift for main (both directions)
        for direction in ("fwd", "rev"):
            st = conv["conditions"]["main"][sname][direction]
            Jsign = st["J"]
            bathL, bathR = st["J_bath_L"], st["J_bath_R"]
            conv.setdefault("balance", {}).setdefault(sname, {})[direction] = dict(
                J=Jsign, J_bath_L=bathL, J_bath_R=bathR,
                rel_dev_L=float((bathL - Jsign) / Jsign),
                rel_dev_R=float((bathR - Jsign) / Jsign),
            )

    # ---- dt comparison from Phase III and Phase II ----
    p3 = json.loads(PHASE3_JSON.read_text())
    dt_comp = {}
    if "dt=0.025" in p3["summary"]:
        for sname in ("topo", "primary"):
            if sname in p3["summary"]["dt=0.025"]:
                f = p3["summary"]["dt=0.025"][sname]["fwd"]
                r = p3["summary"]["dt=0.025"][sname]["rev"]
                mf = p3["summary"]["main"][sname]["fwd"]
                mr = p3["summary"]["main"][sname]["rev"]
                dF = f["J"] - mf["J"]
                seF = float(np.hypot(f["se"], mf["se"]))
                dR_ = r["J"] - mr["J"]
                seR_ = float(np.hypot(r["se"], mr["se"]))
                dt_comp[sname] = dict(
                    delta_J_forward=float(dF), se_forward=seF,
                    delta_J_reverse=float(dR_), se_reverse=seR_,
                    consistent=bool(abs(dF) < 3 * seF and abs(dR_) < 3 * seR_),
                )
    conv["timestep_dt0.025_vs_0.05"] = dt_comp
    conv["averaging_interval_long_vs_main"] = comp.get("averaging_interval", {})
    conv["equilibration_4e7_vs_2e7"] = comp.get("equilibration", {})

    # ---- bootstrap over independent seeds from Phase III main raw CSV ----
    raw = {}
    with open(PHASE3_RAW, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f)
        for row in rd:
            if row["condition"] != "main":
                continue
            key = (row["system"], row["direction"])
            raw.setdefault(key, []).append(float(row["J_signed"]))
    rng = np.random.default_rng(20260220)
    n_boot = 10000
    boot = {}
    for sname in ("topo", "primary", "c1m2", "pure"):
        if (sname, "fwd") not in raw:
            continue
        JF = np.array(raw[(sname, "fwd")])
        JR = np.array(raw[(sname, "rev")])
        nF, nR = JF.size, JR.size
        Rs_boot = np.empty(n_boot)
        for b in range(n_boot):
            f_s = rng.choice(JF, size=nF, replace=True)
            r_s = rng.choice(JR, size=nR, replace=True)
            Rs_boot[b] = rectification(f_s.mean(), r_s.mean(), dT=T_H - T_C)["R_s"]
        mean_point = rectification(JF.mean(), JR.mean(), dT=T_H - T_C)["R_s"]
        boot[sname] = dict(
            n_forward=int(nF), n_reverse=int(nR),
            R_s_point=float(mean_point),
            R_s_mean_boot=float(Rs_boot.mean()),
            R_s_se_boot=float(Rs_boot.std(ddof=1)),
            ci95=[float(np.percentile(Rs_boot, 2.5)), float(np.percentile(Rs_boot, 97.5))],
            p_positive=float((Rs_boot > 0).mean()),
            Rs_boot_sample=[float(v) for v in Rs_boot[:200]],
        )
    # bootstrap Delta R = topo - primary on paired resampling of independent seed sets
    if all((s, d) in raw for s in ("topo", "primary") for d in ("fwd", "rev")):
        JFt, JRt = np.array(raw[("topo", "fwd")]), np.array(raw[("topo", "rev")])
        JFp, JRp = np.array(raw[("primary", "fwd")]), np.array(raw[("primary", "rev")])
        d_boot = np.empty(n_boot)
        for b in range(n_boot):
            rt = rectification(rng.choice(JFt, JFt.size, replace=True).mean(),
                               rng.choice(JRt, JRt.size, replace=True).mean(), dT=T_H - T_C)["R_s"]
            rp = rectification(rng.choice(JFp, JFp.size, replace=True).mean(),
                               rng.choice(JRp, JRp.size, replace=True).mean(), dT=T_H - T_C)["R_s"]
            d_boot[b] = rt - rp
        boot["delta_topo_minus_primary"] = dict(
            dR_point=float(boot["topo"]["R_s_point"] - boot["primary"]["R_s_point"]),
            dR_mean_boot=float(d_boot.mean()), se_boot=float(d_boot.std(ddof=1)),
            ci95=[float(np.percentile(d_boot, 2.5)), float(np.percentile(d_boot, 97.5))],
            p_less_zero=float((d_boot < 0).mean()),
        )
    conv["bootstrap_phase3_main"] = boot

    # phase II validation labels
    if PHASE2_VAL.exists():
        conv["phase2_validation_reference"] = json.loads(PHASE2_VAL.read_text())

    conv["meta"] = dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                        workers=WORKERS, elapsed_s=time.time() - t0,
                        bootstrap_resamples=n_boot)
    PROC.write_text(json.dumps(conv, indent=2))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    for sname, col in (("topo", "k"), ("primary", "C3")):
        st = conv["conditions"]["main"][sname]["fwd"]
        blk = np.asarray(st["mean_block_J"], dtype=float)
        blk_rev = np.asarray(conv["conditions"]["main"][sname]["rev"]["mean_block_J"],
                             dtype=float)
        ax.plot(np.arange(1, blk.size + 1), blk * 1e3,
                "-", color=col, lw=1.2, label=sname + " fwd")
        ax.plot(np.arange(1, blk_rev.size + 1), blk_rev * 1e3,
                "--", color=col, lw=1.0, label=sname + " rev")
    ax.set_xlabel("block index (1e5 steps each)")
    ax.set_ylabel(r"block current $[10^{-3}]$")
    ax.set_title("(a) block-averaged current vs block")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    ax = axes[0, 1]
    for sname, col in (("topo", "k"), ("primary", "C3")):
        st = conv["conditions"]["main"][sname]["fwd"]
        xs = sorted(int(k) for k in st["se_reblocked"])
        ys = [st["se_reblocked"][str(m)] for m in xs]
        ax.loglog(xs, ys, "-o", color=col, label=sname)
    ax.set_xlabel("reblock factor (blocks merged)")
    ax.set_ylabel("SE of mean current")
    ax.set_title("(b) block-size stability of the error bar")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    ax = axes[1, 0]
    vals = []
    for sname in ("topo", "primary"):
        st = conv["conditions"]["main"][sname]["fwd"]
        vals.append(st["block_autocorr"])
    ax.hist(vals[0], bins=10, alpha=0.6, label="topo", color="k", density=True)
    ax.hist(vals[1], bins=10, alpha=0.6, label="primary", color="C3", density=True)
    ax.axvline(0, color="0.3", lw=0.8)
    ax.set_xlabel("lag-1 autocorrelation of block currents")
    ax.set_ylabel("density")
    ax.set_title("(c) block-series autocorrelation")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    if "topo" in boot and "primary" in boot:
        for sname, col in (("topo", "k"), ("primary", "C3")):
            ax.hist(boot[sname]["Rs_boot_sample"], bins=20, alpha=0.5, color=col,
                    label=sname, density=True)
        ax.axvline(0, color="0.3", lw=0.8)
        ax.set_xlabel(r"$R_s$ (bootstrap resamples)")
        ax.set_ylabel("density")
        ax.set_title("(d) bootstrap distributions (first 200 resamples shown)")
        ax.legend(fontsize=8)
    else:
        ax.text(0.5, 0.5, "phase3 raw data missing", ha="center")

    fig.tight_layout()
    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, dpi=160)
    plt.close(fig)
    print("elapsed %.1fs; saved %s and %s" % (time.time() - t0, PROC.name, FIG.name))


if __name__ == "__main__":
    main()
