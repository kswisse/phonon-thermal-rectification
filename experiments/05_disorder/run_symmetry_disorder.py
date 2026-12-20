"""Phase V: symmetry-classified disorder in the uniform-mass mechanical SSH chain.

Proposal §4.6: build a mechanical SSH lattice with uniform mass and an exact chiral
symmetry (constant diagonal stiffness c = t1 + t2, boundary pinnings absorbing the
missing neighbours), verify Gamma (D - cI) Gamma^-1 = -(D - cI) directly, then compare

  sts     : symmetry-preserving bond disorder t_n -> t_n(1 - sigma u_n),
            kappa_i = c - sum(adjacent springs) (diagonal stays exactly c)
  onsite  : chiral-breaking nonnegative random on-site pinning, matched ||Delta D||_F
  nnn     : chiral-breaking random next-nearest-neighbour springs, matched ||Delta D||_F
            (harmonic diagnostics only; integrator has no NNN force)

Transport sweep (lambda_D = 0.1 on-site quartic, forward hot-left / reverse hot-right)
for ordered, sts and onsite at sigma in SIGMAS.  Also checks that arbitrary mass
disorder breaks the SSH chiral symmetry of the original BISL chain.

Raw per-trajectory data -> data/raw/phase5_disorder_transport_raw.csv
Processed summaries    -> data/processed/phase5_disorder.json
Mode diagnostics CSV   -> data/processed/phase5_disorder_modes.csv
Figure                 -> figures/fig8_symmetry_disorder.png
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from dynamics.sweep import run_tasks  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from models.mechanical_ssh import (C_DEFAULT, edge_mode_report,  # noqa: E402
                                   bisl_strain_chiral_residual, chiral_residual,
                                   matched_disorder, mechanical_ssh, perturb_norm)
from transport.rectification import rectification  # noqa: E402

N = 19
T_H, T_C = 1.5, 0.5
LAM = 0.01
LAM_D = 0.1
DT = 0.05
N_EQUIL = 10_000_000
BLOCK_LEN = 100_000
N_BLOCKS = 100
SEEDS_PER_DIR = 4
N_REAL = 8
SIGMAS = [0.1, 0.2, 0.4, 0.6]
WORKERS = 8
RAW = ROOT / "data" / "raw" / "phase5_disorder_transport_raw.csv"
PROC = ROOT / "data" / "processed" / "phase5_disorder.json"
MODE_CSV = ROOT / "data" / "processed" / "phase5_disorder_modes.csv"
FIG = ROOT / "figures" / "fig8_symmetry_disorder.png"


def mode_summary(rep):
    return dict(omega2=rep["omega2"], delta_omega2=rep["delta_omega2"],
                ipr=rep["ipr"], p1=rep["p1"], edge_weight=rep["edge_weight"],
                side=rep["side"], in_window=rep["in_window"])


def nnn_mode_report(pair):
    from models.dynamical_matrix import dynamical_matrix
    from models.mechanical_ssh import nnn_matrix
    m, s, pin, eta = pair["nnn"]
    D = dynamical_matrix(m, springs=s, pinning=pin) + nnn_matrix(N, eta)
    w2, X = np.linalg.eigh(D)
    p = X ** 2
    p = p / p.sum(axis=0, keepdims=True)
    j = int(np.argmin(np.abs(w2 - C_DEFAULT)))
    pj = p[:, j]
    left, right = float(pj[:4].sum()), float(pj[-4:].sum())
    return dict(omega2=float(w2[j]), delta_omega2=float(w2[j] - C_DEFAULT),
                ipr=float(np.sum(pj ** 2)), p1=float(pj[0]),
                edge_weight=float(max(left, right)),
                side="left" if left >= right else "right",
                in_window=bool(abs(w2[j] - C_DEFAULT) < 0.15))


def bootstrap_ci(vals, rng, n_boot=2000):
    a = np.asarray(vals, dtype=float)
    idx = rng.integers(0, a.size, size=(n_boot, a.size))
    means = a[idx].mean(axis=1)
    return [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]


def main():
    t0 = time.time()
    rng_boot = np.random.default_rng(20260220)

    # ---------- harmonic disorder diagnostics + task construction ----------
    mode_rows = []
    pairs = {}       # (sigma, r) -> (pair, diagnostics)
    ordered_rep = edge_mode_report(*mechanical_ssh(N))
    ordered_res, _ = chiral_residual(*mechanical_ssh(N))
    mode_rows.append(dict(disorder_class="ordered", sigma=0.0, realization=0,
                          delta_norm=0.0, chiral_residual=ordered_res,
                          **mode_summary(ordered_rep)))
    for si, sigma in enumerate(SIGMAS):
        for r in range(N_REAL):
            rng = np.random.default_rng(123456 + int(round(sigma * 1000)) * 100 + r)
            pair = matched_disorder(N, sigma, rng)
            diag = {}
            for cls in ("sts", "onsite"):
                m, s, pin = pair[cls]
                res, _ = chiral_residual(m, s, pin)
                rep = edge_mode_report(m, s, pin)
                dn = perturb_norm(m, s, pin)
                diag[cls] = dict(chiral_residual=res, delta_norm=dn, **mode_summary(rep))
                mode_rows.append(dict(disorder_class=cls, sigma=sigma, realization=r,
                                      delta_norm=dn, chiral_residual=res,
                                      **mode_summary(rep)))
            rep_nnn = nnn_mode_report(pair)
            m3, s3, pin3, eta3 = pair["nnn"]
            diag["nnn"] = dict(chiral_residual=float("nan"),
                               delta_norm=pair["delta_norm"], **rep_nnn)
            mode_rows.append(dict(disorder_class="nnn", sigma=sigma, realization=r,
                                  delta_norm=pair["delta_norm"], chiral_residual=float("nan"),
                                  **rep_nnn))
            pairs[(sigma, r)] = (pair, diag)

    # ---------- BISL mass-disorder chiral check ----------
    bisl_check = {}
    m_bisl = bisl_masses(20, 0.5, 2.0)
    r0, _ = bisl_strain_chiral_residual(m_bisl)
    rng_m = np.random.default_rng(777)
    res_m = [bisl_strain_chiral_residual(m_bisl * (1.0 + 0.1 * rng_m.standard_normal(20)))[0]
             for _ in range(20)]
    bisl_check = dict(ordered_residual=float(r0),
                      disordered_10pct_mean=float(np.mean(res_m)),
                      disordered_10pct_min=float(np.min(res_m)),
                      disordered_10pct_max=float(np.max(res_m)))

    # ---------- assemble NEMD tasks ----------
    base_kw = dict(dt=DT, n_equil=N_EQUIL, block_len=BLOCK_LEN, n_blocks=N_BLOCKS)
    tasks = []

    def add_system_tasks(system, class_name, sigma, ri, masses, springs, pinning,
                         seeds, seed_base):
        for direction, (TL, TR) in (("fwd", (T_H, T_C)), ("rev", (T_C, T_H))):
            off = 0 if direction == "fwd" else 500
            for s in range(seeds):
                tasks.append(dict(
                    N=N, m1=1.0, m2=1.0, T_L=TL, T_R=TR, lam=LAM, lamD=LAM_D,
                    seed=seed_base + off + s, kw=base_kw,
                    masses=np.asarray(masses, dtype=float),
                    springs=np.asarray(springs, dtype=float),
                    pinning=np.asarray(pinning, dtype=float),
                    condition=system, system=class_name, direction=direction,
                    realization=ri, sigma=sigma, disorder_class=class_name,
                ))

    m_ord, s_ord, p_ord = mechanical_ssh(N)
    add_system_tasks("ordered_anharm", "ordered", 0.0, 0, m_ord, s_ord, p_ord,
                     seeds=16, seed_base=300000)
    add_system_tasks("ordered_harmonic", "ordered", 0.0, 0, m_ord, s_ord, p_ord,
                     seeds=8, seed_base=310000)
    for a in tasks:
        if a["condition"] == "ordered_harmonic":
            a["lamD"] = 0.0

    for si, sigma in enumerate(SIGMAS):
        for cls in ("sts", "onsite"):
            ci = 0 if cls == "sts" else 1
            for r in range(N_REAL):
                pair, _ = pairs[(sigma, r)]
                m, s, pin = pair[cls]
                seed_base = 400000 + 20000 * si + 5000 * ci + 1000 * r + (0 if cls == "sts" else 0)
                # direction offsets are added inside add_system_tasks via separate seed bases;
                # keep fwd/rev disjoint by shifting rev seeds by 500 below.
                for direction, (TL, TR) in (("fwd", (T_H, T_C)), ("rev", (T_C, T_H))):
                    for k in range(SEEDS_PER_DIR):
                        tasks.append(dict(
                            N=N, m1=1.0, m2=1.0, T_L=TL, T_R=TR, lam=LAM, lamD=LAM_D,
                            seed=seed_base + (0 if direction == "fwd" else 500) + k,
                            kw=base_kw,
                            masses=np.asarray(m, dtype=float),
                            springs=np.asarray(s, dtype=float),
                            pinning=np.asarray(pin, dtype=float),
                            condition="%s_sigma=%.1f" % (cls, sigma),
                            system=cls, direction=direction, realization=r,
                            sigma=sigma, disorder_class=cls,
                        ))

    print("running %d trajectories on %d workers..." % (len(tasks), WORKERS), flush=True)
    results = run_tasks(tasks, workers=WORKERS)
    print("trajectories done in %.0fs" % (time.time() - t0), flush=True)

    # ---------- raw CSV ----------
    RAW.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "system", "sigma", "realization", "direction", "seed",
                    "J_signed", "J_block_se", "J_bath_L", "J_bath_R"])
        for r in results:
            w.writerow([r["condition"], r["system"], r["sigma"], r["realization"],
                        r["direction"], r["seed"], "%.10e" % r["J_avg"],
                        "%.6e" % r["J_se"], "%.6e" % r["J_bath_L"], "%.6e" % r["J_bath_R"]])

    # ---------- aggregate transport ----------
    def aggregate_direction(rows):
        Js = np.array([r["J_avg"] for r in rows])
        mean = float(Js.mean())
        se = float(Js.std(ddof=1) / np.sqrt(Js.size)) if Js.size > 1 else 0.0
        T = np.mean([r["T_local"] for r in rows], axis=0)
        Jp = np.mean([r["J_profile"] for r in rows], axis=0)
        return dict(J=mean, se=se, Js=[float(v) for v in Js],
                    T_local=[float(v) for v in T], J_profile=[float(v) for v in Jp],
                    J_bath_L=float(np.mean([r["J_bath_L"] for r in rows])),
                    J_bath_R=float(np.mean([r["J_bath_R"] for r in rows])))

    transport = {}
    # ordered conditions
    for cond_name, entry_key in (("ordered_anharm", "ordered_anharm"),
                                 ("ordered_harmonic", "ordered_harmonic")):
        rows = [r for r in results if r["condition"] == cond_name]
        fwd = aggregate_direction([r for r in rows if r["direction"] == "fwd"])
        rev = aggregate_direction([r for r in rows if r["direction"] == "rev"])
        res = rectification(fwd["J"], rev["J"], fwd["se"], rev["se"], dT=T_H - T_C)
        transport[cond_name] = dict(fwd=fwd, rev=rev, **res)

    for sigma in SIGMAS:
        for cls in ("sts", "onsite"):
            cname = "%s_sigma=%.1f" % (cls, sigma)
            per_real = []
            for r in range(N_REAL):
                rows = [x for x in results if x["condition"] == cname
                        and x["realization"] == r]
                fwd = aggregate_direction([x for x in rows if x["direction"] == "fwd"])
                rev = aggregate_direction([x for x in rows if x["direction"] == "rev"])
                res = rectification(fwd["J"], rev["J"], fwd["se"], rev["se"],
                                    dT=T_H - T_C)
                per_real.append(dict(realization=r, fwd=fwd, rev=rev, **res))
            Rs = np.array([p["R_s"] for p in per_real])
            se_Rs = float(Rs.std(ddof=1) / np.sqrt(N_REAL))
            ci = bootstrap_ci(Rs, rng_boot)
            agg_rows = [x for x in results if x["condition"] == cname]
            fwd_all = aggregate_direction([x for x in agg_rows if x["direction"] == "fwd"])
            rev_all = aggregate_direction([x for x in agg_rows if x["direction"] == "rev"])
            agg = rectification(fwd_all["J"], rev_all["J"], fwd_all["se"], rev_all["se"],
                                dT=T_H - T_C)
            # harmonic mode metrics over realisations
            modes = [diag[cls] for (s, r), (pair, diag) in pairs.items() if s == sigma]
            transport[cname] = dict(
                sigma=sigma, disorder_class=cls, n_real=N_REAL,
                R_s=float(Rs.mean()), se_R_s=se_Rs,
                R_s_ci95=ci, R_s_per_realization=[float(v) for v in Rs],
                R_s_aggregate=float(agg["R_s"]),
                se_R_s_aggregate=float(agg["se_R_s"]),
                J_F_aggregate=float(agg["J_F"]), J_R_aggregate=float(agg["J_R"]),
                J_forward_signed=float(fwd_all["J"]), J_forward_se=float(fwd_all["se"]),
                J_reverse_signed=float(rev_all["J"]), J_reverse_se=float(rev_all["se"]),
                G_avg_aggregate=float(agg["G_avg"]),
                per_realization=per_real,
                T_fwd=fwd_all["T_local"], T_rev=rev_all["T_local"],
                J_profile_fwd=fwd_all["J_profile"],
                J_bath_L=float(np.mean([p["fwd"]["J_bath_L"] for p in per_real])),
                J_bath_R=float(np.mean([p["rev"]["J_bath_R"] for p in per_real])),
                modes=dict(
                    delta_omega2_mean=float(np.mean([m["delta_omega2"] for m in modes])),
                    delta_omega2_std=float(np.std([m["delta_omega2"] for m in modes], ddof=1)),
                    ipr_mean=float(np.mean([m["ipr"] for m in modes])),
                    ipr_std=float(np.std([m["ipr"] for m in modes], ddof=1)),
                    edge_weight_mean=float(np.mean([m["edge_weight"] for m in modes])),
                    edge_weight_std=float(np.std([m["edge_weight"] for m in modes], ddof=1)),
                    chiral_residual_mean=float(np.mean([m["chiral_residual"] for m in modes])),
                    delta_norm_mean=float(np.mean([m["delta_norm"] for m in modes])),
                ),
            )
            print("%-18s R_s=%+.4f+-%.4f CI=[%+.4f,%+.4f] agg=%.4f (%.0fs)" % (
                cname, Rs.mean(), se_Rs, ci[0], ci[1], agg["R_s"], time.time() - t0),
                flush=True)

    # paired differences onsite - sts (matched realisations)
    paired = {}
    for sigma in SIGMAS:
        a = transport["sts_sigma=%.1f" % sigma]["R_s_per_realization"]
        b = transport["onsite_sigma=%.1f" % sigma]["R_s_per_realization"]
        d = np.asarray(b) - np.asarray(a)
        paired["sigma=%.1f" % sigma] = dict(
            mean=float(d.mean()), se=float(d.std(ddof=1) / np.sqrt(d.size)),
            ci95=bootstrap_ci(d, rng_boot),
            per_realization=[float(v) for v in d],
        )
        print("paired onsite-sts sigma=%.1f: %+.4f+-%.4f CI=[%+.4f,%+.4f]" % (
            sigma, d.mean(), d.std(ddof=1) / np.sqrt(d.size),
            paired["sigma=%.1f" % sigma]["ci95"][0],
            paired["sigma=%.1f" % sigma]["ci95"][1]), flush=True)

    # ---------- processed JSON ----------
    meta = dict(N=N, model=dict(t1=0.5, t2=2.0, c=C_DEFAULT, mass=1.0),
                T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                n_equil=N_EQUIL, block_len=BLOCK_LEN, n_blocks=N_BLOCKS,
                seeds_per_direction=SEEDS_PER_DIR, n_realizations=N_REAL,
                sigmas=SIGMAS, workers=WORKERS, elapsed_s=time.time() - t0,
                ordered_harmonic=dict(Sigma=ordered_rep["omega2"],
                                      ipr=ordered_rep["ipr"], p1=ordered_rep["p1"]),
                bisl_chiral_check=bisl_check,
                normalization="bond disorder t_n(1-sigma u_n); onsite and nnn matched to same ||Delta D||_F per realisation")
    PROC.parent.mkdir(parents=True, exist_ok=True)
    PROC.write_text(json.dumps(dict(
        meta=meta, transport=transport, paired_onsite_minus_sts=paired,
        harmonic_modes=mode_rows,
    ), indent=2))

    keys = []
    for row in mode_rows:
        for k in row:
            if k not in keys:
                keys.append(k)
    with open(MODE_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for row in mode_rows:
            w.writerow(row)

    # ---------- figure ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    ax = axes[0, 0]
    for cls, col, mk in (("sts", "k", "o"), ("onsite", "C3", "s"), ("nnn", "C0", "^")):
        xs, ys, ye = [], [], []
        for sigma in SIGMAS:
            vals = [row["delta_omega2"] for row in mode_rows
                    if row["disorder_class"] == cls and abs(row["sigma"] - sigma) < 1e-9]
            xs.append(sigma)
            ys.append(np.mean(vals))
            ye.append(np.std(vals, ddof=1))
        ax.errorbar(xs, ys, yerr=ye, marker=mk, color=col, capsize=3, label=cls)
    ax.axhline(0, color="0.5", lw=0.8, ls=":")
    ax.set_xlabel(r"disorder strength $\sigma$")
    ax.set_ylabel(r"$\omega^2_{\rm edge} - c$")
    ax.set_title("(a) edge-mode frequency shift")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[0, 1]
    for cls, col, mk in (("sts", "k", "o"), ("onsite", "C3", "s"), ("nnn", "C0", "^")):
        xs, ys, ye = [], [], []
        for sigma in SIGMAS:
            vals = [row["ipr"] for row in mode_rows
                    if row["disorder_class"] == cls and abs(row["sigma"] - sigma) < 1e-9]
            xs.append(sigma)
            ys.append(np.mean(vals))
            ye.append(np.std(vals, ddof=1))
        ax.errorbar(xs, ys, yerr=ye, marker=mk, color=col, capsize=3, label=cls)
    ax.set_xlabel(r"disorder strength $\sigma$")
    ax.set_ylabel("edge-mode IPR")
    ax.set_title("(b) edge-mode localization")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 0]
    base = transport["ordered_anharm"]
    ax.axhspan(base["R_s"] - base["se_R_s"], base["R_s"] + base["se_R_s"],
               color="0.8", label="ordered")
    for cls, col, mk in (("sts", "k", "o"), ("onsite", "C3", "s")):
        xs, ys, ye = [], [], []
        for sigma in SIGMAS:
            e = transport["%s_sigma=%.1f" % (cls, sigma)]
            xs.append(sigma)
            ys.append(e["R_s"])
            ye.append(e["se_R_s"])
        ax.errorbar(xs, ys, yerr=ye, marker=mk, color=col, capsize=3, label=cls)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xlabel(r"disorder strength $\sigma$")
    ax.set_ylabel(r"$R_s$")
    ax.set_title("(c) rectification vs disorder")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    ax.plot(transport["ordered_anharm"]["T_fwd"], "-o", color="0.4", ms=3,
            label="ordered fwd")
    for cls, col in (("sts", "k"), ("onsite", "C3")):
        e = transport["%s_sigma=0.4" % cls]
        ax.plot(e["T_rev"], "--s", color=col, ms=3, label=cls + r" $\sigma=0.4$ rev")
    ax.set_xlabel("site n")
    ax.set_ylabel(r"$T_n$")
    ax.set_title("(d) temperature profiles")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, dpi=160)
    plt.close(fig)
    print("saved %s, %s, %s, %s" % (RAW.name, PROC.name, MODE_CSV.name, FIG.name))


if __name__ == "__main__":
    main()
