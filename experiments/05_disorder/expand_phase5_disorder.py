"""Phase V expansion: expand STS vs onsite disorder from 8 pilot realizations
to 32 realizations per condition, keeping all pilot data untouched.

Evaluates edge-state localization robustness and thermal-rectification
robustness INDEPENDENTLY. Generates figures/fig8_disorder_robustness.png.

Outputs (do NOT overwrite original pilot files):
  data/raw/phase5_disorder_expanded_raw.csv
  data/processed/phase5_disorder_expanded.json
  data/processed/phase5_disorder_modes_expanded.csv
  figures/fig8_disorder_robustness.png
"""
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dynamics.integrators import run_trajectory  # noqa: E402
from models.mechanical_ssh import (C_DEFAULT, chiral_residual,  # noqa: E402
                                   edge_mode_report, matched_disorder,
                                   mechanical_ssh, perturb_norm)
from transport.rectification import rectification  # noqa: E402

N = 19
T_H, T_C = 1.5, 0.5
LAM, LAM_D, DT = 0.01, 0.1, 0.05
SIGMAS = [0.1, 0.2, 0.4, 0.6]
N_REAL_TOTAL = 32
N_PILOT = 8
SEEDS_NEW = 2
N_EQUIL_NEW = 5_000_000
BLOCK_LEN_NEW = 100_000
N_BLOCKS_NEW = 50
WORKERS = 8

PILOT_RAW = ROOT / "data" / "raw" / "phase5_disorder_transport_raw.csv"
RAW_OUT = ROOT / "data" / "raw" / "phase5_disorder_expanded_raw.csv"
PROC_OUT = ROOT / "data" / "processed" / "phase5_disorder_expanded.json"
MODE_OUT = ROOT / "data" / "processed" / "phase5_disorder_modes_expanded.csv"
FIG_OUT = ROOT / "figures" / "fig8_disorder_robustness.png"


def _bootstrap_ci(vals, rng, n_boot=5000):
    a = np.asarray(vals, dtype=float)
    idx = rng.integers(0, a.size, size=(n_boot, a.size))
    m = a[idx].mean(axis=1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


def _worker(task):
    cls, sigma, ri, direction, seed_k, masses, springs, pinning = task
    TL, TR = (T_H, T_C) if direction == "fwd" else (T_C, T_H)
    Tbath = np.zeros(N)
    lamv = np.zeros(N)
    Tbath[0], Tbath[-1] = TL, TR
    lamv[0], lamv[-1] = LAM, LAM
    seed = 800000 + int(round(sigma * 1000)) * 1000 + (0 if cls == "sts" else 500) \
        + ri * 10 + (0 if direction == "fwd" else 5) + seed_k
    rng = np.random.default_rng(12345 + seed)
    x0 = np.zeros(N)
    v0 = rng.normal(0.0, np.sqrt(0.5 * (T_H + T_C) / masses))
    alpha = np.zeros(N - 1)
    beta = np.zeros(N - 1)
    _, _, block_J, _, _, _ = run_trajectory(
        x0, v0, masses.astype(np.float64), Tbath, lamv, springs.astype(np.float64),
        LAM_D, DT, N_EQUIL_NEW, BLOCK_LEN_NEW, N_BLOCKS_NEW, seed,
        pinning.astype(np.float64), alpha, beta
    )
    return dict(
        disorder_class=cls, sigma=sigma, realization=ri, direction=direction,
        seed=seed, J_signed=float(block_J.mean()), source="expanded_r8_31"
    )


def main():
    t0 = time.time()
    rng_boot = np.random.default_rng(20261220)

    # 1. Harmonic diagnostics for ALL 32 realizations (including pilot r=0..7)
    mode_rows = []
    pairs = {}
    m0, s0, p0 = mechanical_ssh(N)
    res0, _ = chiral_residual(m0, s0, p0)
    rep0 = edge_mode_report(m0, s0, p0)
    mode_rows.append(dict(
        disorder_class="ordered", sigma=0.0, realization=0, delta_norm=0.0,
        chiral_residual=res0, omega2=rep0["omega2"], delta_omega2=rep0["delta_omega2"],
        ipr=rep0["ipr"], p1=rep0["p1"], edge_weight=rep0["edge_weight"],
        side=rep0["side"], in_window=rep0["in_window"]
    ))
    for sigma in SIGMAS:
        for r in range(N_REAL_TOTAL):
            rng = np.random.default_rng(123456 + int(round(sigma * 1000)) * 100 + r)
            pair = matched_disorder(N, sigma, rng)
            pairs[(sigma, r)] = pair
            for cls in ("sts", "onsite"):
                m, s, pin = pair[cls]
                res, _ = chiral_residual(m, s, pin)
                rep = edge_mode_report(m, s, pin)
                dn = perturb_norm(m, s, pin)
                mode_rows.append(dict(
                    disorder_class=cls, sigma=sigma, realization=r, delta_norm=dn,
                    chiral_residual=res, omega2=rep["omega2"], delta_omega2=rep["delta_omega2"],
                    ipr=rep["ipr"], p1=rep["p1"], edge_weight=rep["edge_weight"],
                    side=rep["side"], in_window=rep["in_window"]
                ))

    with open(MODE_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(mode_rows[0].keys()))
        w.writeheader()
        w.writerows(mode_rows)

    # 2. Load pilot transport data (r=0..7)
    combined_rows = []
    with open(PILOT_RAW, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["system"] in ("sts", "onsite") and row.get("realization", "") != "":
                combined_rows.append(dict(
                    disorder_class=row["system"],
                    sigma=float(row["sigma"]),
                    realization=int(row["realization"]),
                    direction=row["direction"],
                    seed=int(row["seed"]),
                    J_signed=float(row["J_signed"]),
                    source="pilot_r0_7",
                ))
    ordered_anharm = []
    with open(PILOT_RAW, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row.get("system") == "ordered_anharm" or row.get("disorder_class") == "ordered_anharm":
                ordered_anharm.append(row)

    # 3. Run new realizations r=8..31
    tasks = []
    for sigma in SIGMAS:
        for r in range(N_PILOT, N_REAL_TOTAL):
            pair = pairs[(sigma, r)]
            for cls in ("sts", "onsite"):
                m, s, pin = pair[cls]
                for d in ("fwd", "rev"):
                    for k in range(SEEDS_NEW):
                        tasks.append((cls, sigma, r, d, k, m, s, pin))

    print(f"Running {len(tasks)} new Phase V disorder trajectories (r={N_PILOT}..{N_REAL_TOTAL-1})...", flush=True)
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        new_rows = list(ex.map(_worker, tasks))
    elapsed = time.time() - t0
    print(f"Done in {elapsed:.1f}s", flush=True)

    combined_rows.extend(new_rows)
    with open(RAW_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(combined_rows[0].keys()))
        w.writeheader()
        w.writerows(combined_rows)

    # 4. Separate summaries: (A) localization robustness, (B) rectification robustness
    loc_summary = {}
    rect_summary = {}
    paired_diff = {}
    for sigma in SIGMAS:
        skey = f"sigma={sigma:.1f}"
        loc_summary[skey] = {}
        rect_summary[skey] = {}
        rs_by_cls = {}
        for cls in ("sts", "onsite"):
            m_sub = [x for x in mode_rows if x["disorder_class"] == cls and x["sigma"] == sigma]
            loc_summary[skey][cls] = dict(
                n_real=len(m_sub),
                chiral_residual_max=float(max(x["chiral_residual"] for x in m_sub)),
                delta_omega2_abs_mean=float(np.mean([abs(x["delta_omega2"]) for x in m_sub])),
                delta_omega2_abs_std=float(np.std([abs(x["delta_omega2"]) for x in m_sub], ddof=1)),
                ipr_mean=float(np.mean([x["ipr"] for x in m_sub])),
                ipr_se=float(np.std([x["ipr"] for x in m_sub], ddof=1) / np.sqrt(len(m_sub))),
                edge_weight_mean=float(np.mean([x["edge_weight"] for x in m_sub])),
                in_window_frac=float(np.mean([1.0 if x["in_window"] else 0.0 for x in m_sub])),
            )
            # per-realization R_s
            rs_list = []
            jf_list = []
            jr_list = []
            for r in range(N_REAL_TOTAL):
                sub_f = [x["J_signed"] for x in combined_rows if x["disorder_class"] == cls
                         and abs(x["sigma"] - sigma) < 1e-9 and x["realization"] == r and x["direction"] == "fwd"]
                sub_r = [x["J_signed"] for x in combined_rows if x["disorder_class"] == cls
                         and abs(x["sigma"] - sigma) < 1e-9 and x["realization"] == r and x["direction"] == "rev"]
                if not sub_f or not sub_r:
                    continue
                jf, jr = float(np.mean(sub_f)), float(np.mean(sub_r))
                jf_list.append(jf)
                jr_list.append(jr)
                rs_list.append(rectification(jf, jr, dT=T_H - T_C)["R_s"])
            arr = np.array(rs_list)
            rs_by_cls[cls] = arr
            rect_summary[skey][cls] = dict(
                n_real=int(arr.size),
                R_s_mean=float(arr.mean()),
                R_s_se=float(arr.std(ddof=1) / np.sqrt(arr.size)),
                ci95=_bootstrap_ci(arr, rng_boot),
                G_avg_mean=float(np.mean([(abs(a) + abs(b)) / (2.0 * (T_H - T_C)) for a, b in zip(jf_list, jr_list)])),
            )
        diff = rs_by_cls["onsite"] - rs_by_cls["sts"]
        paired_diff[skey] = dict(
            n_real=int(diff.size),
            mean=float(diff.mean()),
            se=float(diff.std(ddof=1) / np.sqrt(diff.size)),
            ci95=_bootstrap_ci(diff, rng_boot),
            p_less_zero=float((diff < 0).mean()),
        )

    # Read ordered baseline from original pilot JSON
    pilot_json = json.loads((ROOT / "data" / "processed" / "phase5_disorder.json").read_text(encoding="utf-8"))
    ord_rs = pilot_json["transport"]["ordered_anharm"]["R_s"]
    ord_se = pilot_json["transport"]["ordered_anharm"]["se_R_s"]

    out = dict(
        meta=dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                  n_real_total=N_REAL_TOTAL, n_pilot=N_PILOT, sigmas=SIGMAS,
                  elapsed_s=elapsed,
                  ordered_anharm_R_s=ord_rs, ordered_anharm_se=ord_se),
        localization_robustness=loc_summary,
        rectification_robustness=rect_summary,
        paired_onsite_minus_sts=paired_diff,
    )
    PROC_OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("\n=== PHASE V EXPANDED RESULTS (N_REAL=32/condition) ===")
    print(f"Ordered anharmonic baseline: R_s = {ord_rs:+.5f} ± {ord_se:.5f}")
    for sigma in SIGMAS:
        sk = f"sigma={sigma:.1f}"
        ls, lo = loc_summary[sk]["sts"], loc_summary[sk]["onsite"]
        rs, ro = rect_summary[sk]["sts"], rect_summary[sk]["onsite"]
        pd = paired_diff[sk]
        print(f"{sk}:")
        print(f"  LOC  STS   : max|chiral|={ls['chiral_residual_max']:.1e}, <|Δω²|>={ls['delta_omega2_abs_mean']:.4f}, IPR={ls['ipr_mean']:.3f}, in_win={ls['in_window_frac']:.2f}")
        print(f"  LOC  onsite: max|chiral|={lo['chiral_residual_max']:.1e}, <|Δω²|>={lo['delta_omega2_abs_mean']:.4f}, IPR={lo['ipr_mean']:.3f}, in_win={lo['in_window_frac']:.2f}")
        print(f"  RECT STS   : R_s={rs['R_s_mean']:+.4f}±{rs['R_s_se']:.4f} CI95={np.round(rs['ci95'],4)}")
        print(f"  RECT onsite: R_s={ro['R_s_mean']:+.4f}±{ro['R_s_se']:.4f} CI95={np.round(ro['ci95'],4)}")
        print(f"  PAIRED onsite-STS: {pd['mean']:+.4f}±{pd['se']:.4f} CI95={np.round(pd['ci95'],4)} p(<0)={pd['p_less_zero']:.3f}")

    # 5. Generate missing figures/fig8_disorder_robustness.png
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sig = np.array(SIGMAS)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    # (a) Edge mode frequency shift |Δω²|
    ax = axes[0, 0]
    for cls, col, mk, lbl in (("sts", "C0", "o", "STS (chiral-preserving)"),
                              ("onsite", "C3", "s", "On-site (chiral-breaking)")):
        y = [loc_summary[f"sigma={s:.1f}"][cls]["delta_omega2_abs_mean"] for s in SIGMAS]
        e = [loc_summary[f"sigma={s:.1f}"][cls]["delta_omega2_abs_std"] / np.sqrt(N_REAL_TOTAL) for s in SIGMAS]
        ax.errorbar(sig, y, yerr=e, marker=mk, color=col, lw=1.6, capsize=3, label=lbl)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Mean $|\Delta \omega^2|$ from mid-gap")
    ax.set_title(r"(a) Edge-mode spectral pinning ($N_{\mathrm{real}}=32$)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (b) Edge-state localization IPR
    ax = axes[0, 1]
    for cls, col, mk, lbl in (("sts", "C0", "o", "STS (chiral-preserving)"),
                              ("onsite", "C3", "s", "On-site (chiral-breaking)")):
        y = [loc_summary[f"sigma={s:.1f}"][cls]["ipr_mean"] for s in SIGMAS]
        e = [loc_summary[f"sigma={s:.1f}"][cls]["ipr_se"] for s in SIGMAS]
        ax.errorbar(sig, y, yerr=e, marker=mk, color=col, lw=1.6, capsize=3, label=lbl)
    ax.axhline(rep0["ipr"], color="k", ls="--", lw=1.0, label="Ordered")
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel("Edge-mode IPR")
    ax.set_title("(b) Edge-state localization robustness")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (c) Thermal rectification R_s(sigma)
    ax = axes[1, 0]
    for cls, col, mk, lbl in (("sts", "C0", "o", "STS (chiral-preserving)"),
                              ("onsite", "C3", "s", "On-site (chiral-breaking)")):
        y = np.array([rect_summary[f"sigma={s:.1f}"][cls]["R_s_mean"] for s in SIGMAS])
        lo = np.array([y[i] - rect_summary[f"sigma={SIGMAS[i]:.1f}"][cls]["ci95"][0] for i in range(len(SIGMAS))])
        hi = np.array([rect_summary[f"sigma={SIGMAS[i]:.1f}"][cls]["ci95"][1] - y[i] for i in range(len(SIGMAS))])
        ax.errorbar(sig, y, yerr=[lo, hi], marker=mk, color=col, lw=1.6, capsize=3, label=lbl)
    ax.axhline(ord_rs, color="k", ls="--", lw=1.0, label="Ordered baseline")
    ax.axhline(0.0, color="0.5", lw=0.7)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Signed rectification $R_s$")
    ax.set_title("(c) Rectification robustness (95% bootstrap CI)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (d) Paired difference onsite - STS
    ax = axes[1, 1]
    dy = np.array([paired_diff[f"sigma={s:.1f}"]["mean"] for s in SIGMAS])
    dlo = np.array([dy[i] - paired_diff[f"sigma={SIGMAS[i]:.1f}"]["ci95"][0] for i in range(len(SIGMAS))])
    dhi = np.array([paired_diff[f"sigma={SIGMAS[i]:.1f}"]["ci95"][1] - dy[i] for i in range(len(SIGMAS))])
    ax.errorbar(sig, dy, yerr=[dlo, dhi], marker="D", color="C2", lw=1.8, capsize=4, label="on-site − STS")
    ax.axhline(0.0, color="0.3", ls="--", lw=0.9)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Paired $\Delta R_s = R_{s,\mathrm{onsite}} - R_{s,\mathrm{STS}}$")
    ax.set_title("(d) Paired disorder-class difference (95% CI)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    FIG_OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT, dpi=160)
    plt.close(fig)
    print(f"Saved {FIG_OUT.name}", flush=True)


if __name__ == "__main__":
    main()
