"""Phase III mode-matching table: topological edge mode vs trivial boundary resonances.

For each candidate (topological reference, trivial mirror, pure-pinning control,
transport-matched primary control and its k1 variants, C1-matched line points) this
script computes:
  - harmonic mode diagnostics (omega^2, profile, p1, IPR, EW4, xi, C1=m1 X1^2)
  - site-1 LDOS decomposed into acoustic / in-gap / optical bands
  - extra localized modes outside the gap
  - residual mismatch relative to the topological reference
  - harmonic NEMD conductance (lamD=0, 4-8 seeds, forward bias)

Writes data/processed/phase3_mode_matching.{json,csv} and figures/fig5_mode_matching.png.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from controls.mode_matching import (compare_to_topo, chain_diagnostics,  # noqa: E402
                                    flat_row, primary_mode)
from controls.trivial_boundary import (TRIVIAL_M1, TRIVIAL_M2, c1_line_m1,  # noqa: E402
                                       family_arrays, primary_control)
from dynamics.nemd import run_condition_parallel  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402

N = 20
GAP_MASSES = (TRIVIAL_M1, TRIVIAL_M2)
HARM_KW = dict(dt=0.05, n_equil=6_000_000, block_len=200_000, n_blocks=40)


def candidates():
    out = {}
    out["topo_ref"] = dict(masses=bisl_masses(N, 0.5, 2.0))
    out["triv_mirror"] = dict(masses=bisl_masses(N, TRIVIAL_M1, TRIVIAL_M2))
    m, s, p = family_arrays(TRIVIAL_M1, 0.5, 1.0)
    out["pure_pin"] = dict(masses=m, springs=s, pinning=p)
    for k1 in (0.70, 0.75, 0.80):
        m, s, p = primary_control(k1=k1)
        tag = "primary_k%.2f" % k1
        out[tag] = dict(masses=m, springs=s, pinning=p)
    for m2p in (1.0, 1.5, 2.0):
        m, s, p = family_arrays(c1_line_m1(m2p), m2p, 1.0)
        out["C1_m2=%.1f" % m2p] = dict(masses=m, springs=s, pinning=p)
    for m2p in (0.5, 2.0):
        m, s, p = family_arrays(0.5, m2p, 1.0)
        out["m1=.5_m2=%.1f" % m2p] = dict(masses=m, springs=s, pinning=p)
    return out


def main():
    t0 = time.time()
    cands = candidates()
    diags = {}
    for name, c in cands.items():
        diags[name] = chain_diagnostics(c["masses"], springs=c.get("springs"),
                                        pinning=c.get("pinning"), gap_masses=GAP_MASSES)
    topo = diags["topo_ref"]

    rows, full = [], {}
    for name, c in cands.items():
        d = diags[name]
        mm = None if name == "topo_ref" else compare_to_topo(topo, d)
        # harmonic conductance: forward bias only (linear harmonic system => J_R = -J_F)
        n_seeds = 8 if name in ("topo_ref", "primary_k0.75", "triv_mirror") else 4
        r = run_condition_parallel(
            N, 0.5, 2.0, 1.5, 0.5, 0.01, 0.0, n_seeds=n_seeds, seed_base=500,
            workers=8, masses=c["masses"], pinning=c.get("pinning"),
            springs=c.get("springs"), **HARM_KW)
        mo = primary_mode(d)
        row = flat_row(name, d, mm)
        row.update(
            m1p=float(c["masses"][0]), m2p=float(c["masses"][1]),
            k1=float(c["springs"][0]) if c.get("springs") is not None else 1.0,
            kappa1=float(c["pinning"][0]) if c.get("pinning") is not None else 0.0,
            kappa2=float(c["pinning"][1]) if c.get("pinning") is not None else 0.0,
            kappaR=float(c["pinning"][-1]) if c.get("pinning") is not None else 0.0,
            J_harm=float(r["J"]), J_harm_se=float(r["se"]), n_seeds_harm=n_seeds,
        )
        rows.append(row)
        full[name] = dict(
            params=dict(m1p=row["m1p"], m2p=row["m2p"], k1=row["k1"],
                        kappa1=row["kappa1"], kappa2=row["kappa2"], kappaR=row["kappaR"]),
            diag={k: v for k, v in d.items() if k not in ("spectrum",)},
            spectrum=d["spectrum"],
            profile=mo["p"] if mo is not None else None,
            mismatch=mm,
            J_harm=float(r["J"]), J_harm_se=float(r["se"]),
            T_local=[float(v) for v in r["T_local"]],
        )
        print("%-15s ac/gap/op=%.3f/%.3f/%.3f C1=%.4f p1=%.4f ipr=%.4f profl1=%s "
              "nextra=%d J_harm=%.4e+-%.1e (%.0fs)" % (
                  name, d["ldos"]["acoustic"], d["ldos"]["gap"], d["ldos"]["optical"],
                  row.get("C1", float("nan")), row.get("p1", float("nan")),
                  row.get("ipr", float("nan")),
                  ("%.4f" % mm["profile_l1"]) if mm else "-",
                  len(d["extra_localized"]), r["J"], r["se"], time.time() - t0),
              flush=True)

    # ---- save ----
    proc = ROOT / "data" / "processed"
    proc.mkdir(parents=True, exist_ok=True)
    (proc / "phase3_mode_matching.json").write_text(
        json.dumps(dict(rows=full, meta=dict(N=N, harm_kw=HARM_KW,
                                             elapsed_s=time.time() - t0)), indent=2))
    keys = []
    for row in rows:
        for k in row:
            if k not in keys:
                keys.append(k)
    with open(proc / "phase3_mode_matching.csv", "w", encoding="utf-8") as f:
        f.write(",".join(keys) + "\n")
        for row in rows:
            f.write(",".join(str(row.get(k, "")) for k in keys) + "\n")

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    ax = axes[0]
    show = [("topo_ref", "topological edge mode", "k", "-o"),
            ("primary_k0.75", "trivial control (primary)", "C3", "-s"),
            ("pure_pin", "trivial pure-pinning control", "C0", "--^")]
    for name, label, col, fmt in show:
        prof = np.asarray(full[name]["profile"])
        ax.semilogy(np.arange(1, N + 1), np.maximum(prof, 1e-8), fmt, color=col,
                    ms=4, lw=1.2, label=label)
    ax.set_xlabel("site n")
    ax.set_ylabel(r"$p_n = x_n^2 / \sum_m x_m^2$")
    ax.set_title("(a) in-gap mode profile")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for name, col, off in [("topo_ref", "k", 0.0), ("primary_k0.75", "C3", 0.08)]:
        sp = full[name]["spectrum"]
        w2 = np.asarray(sp["omega2"])
        ld = np.asarray(sp["ldos1"])
        msk = ld > 1e-4
        ax.vlines(w2[msk] + off, 1e-4, ld[msk], color=col, lw=1.6,
                  label=("topological" if off == 0 else "trivial control"))
        ax.plot(w2[msk] + off, ld[msk], "o", color=col, ms=2.5)
    ax.axvspan(1.0, 4.0, color="0.9", zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel(r"$\omega^2$")
    ax.set_ylabel(r"site-1 LDOS weight $m_1 X_{1j}^2$")
    ax.set_title("(b) contact spectral weight (shaded: gap)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    for row in rows:
        if row["name"] in ("topo_ref", "triv_mirror"):
            continue
        ax.errorbar(row["ldos_acoustic"], row["J_harm"] * 1e3,
                    yerr=row["J_harm_se"] * 1e3, fmt="o", ms=4, capsize=2)
        ax.annotate(row["name"].replace("primary_", "prim"), (row["ldos_acoustic"],
                    row["J_harm"] * 1e3), fontsize=6, xytext=(2, 2),
                    textcoords="offset points")
    ax.axhline(full["topo_ref"]["J_harm"] * 1e3, color="k", ls="--", lw=1,
               label="topological $J_{harm}$")
    ax.axvline(topo["ldos"]["acoustic"], color="k", ls=":", lw=1,
               label="topological acoustic weight")
    ax.set_xlabel("site-1 LDOS weight in acoustic band")
    ax.set_ylabel(r"harmonic current $J_{harm}\ [10^{-3}]$")
    ax.set_title("(c) conductance vs acoustic contact weight")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "fig5_mode_matching.png", dpi=160)
    plt.close(fig)
    print("saved phase3_mode_matching.{json,csv} and figures/fig5_mode_matching.png")


if __name__ == "__main__":
    main()
