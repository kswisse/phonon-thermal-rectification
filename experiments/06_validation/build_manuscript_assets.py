"""Build manuscript figures and tables from saved Phase I-VI outputs.

Read-only with respect to data/ and figures/: writes only under manuscript/.
No simulations are run.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "data" / "processed"
RAW = ROOT / "data" / "raw"
OUT = ROOT / "manuscript"
FIG = OUT / "figures"
TAB = OUT / "tables"
FIG.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

# Colour-blind-safe palette (Okabe-Ito).
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
YELLOW = "#E69F00"
GREY = "#555555"

plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "font.size": 9,
    "axes.titlesize": 9.5,
    "axes.labelsize": 9,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.4,
    "lines.markersize": 4.5,
    "errorbar.capsize": 2.5,
    "mathtext.fontset": "dejavuserif",
    "savefig.dpi": 300,
    "figure.dpi": 150,
})


def load(name: str):
    return json.loads((PROC / name).read_text(encoding="utf-8"))


def save_fig(fig, stem: str):
    fig.savefig(FIG / f"{stem}.png", bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def panel(ax, letter: str, x: float = -0.16, y: float = 1.04):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom", ha="left")


# Presentation-only maps for the Markdown tables.  The CSV files keep the
# machine-readable column names and raw values.
TABLE_SPECS = {
    "table1_protocols.md": {
        "headers": {"N": "$N$", "dt": r"$\Delta t$", "Seeds": "Seeds/direction"},
        "values": {
            "Integrator": {
                "BAOAB, fastmath=True": "BAOAB, `fastmath=True`",
                "BAOAB, fastmath=False": "BAOAB, `fastmath=False`",
                "BAOAB, fastmath=False, exact OU work": "BAOAB, `fastmath=False`, exact OU work",
            },
        },
    },
    "table2_topology_diagnostics.md": {
        "headers": {
            "config": "Configuration", "N": "$N$", "m1": "$m_1$", "m2": "$m_2$",
            "t1": "$t_1$", "t2": "$t_2$", "nu": r"$\nu$",
            "nu_analytic": r"$\nu_{\mathrm{analytic}}$",
            "gap_lo": r"$\omega_{\mathrm{lo}}^2$", "gap_hi": r"$\omega_{\mathrm{hi}}^2$",
            "n_edge": r"$n_{\mathrm{edge}}$", "mode_index": "Mode",
            "omega2": r"$\omega^2$", "omega": r"$\omega$",
            "ipr": r"$\mathrm{IPR}$", "xi_left": r"$\xi_{\mathrm{L}}$",
            "xi_right": r"$\xi_{\mathrm{R}}$",
            "edge_weight_left": r"$w_{\mathrm{L}}$",
            "edge_weight_right": r"$w_{\mathrm{R}}$", "side": "Side",
        },
        "values": {
            "config": {"N20_topo": "N20 topo", "N20_triv": "N20 triv",
                       "N21_topo": "N21 topo", "N21_triv": "N21 triv"},
        },
    },
    "table3_phase2_baseline.md": {
        "headers": {
            "system": "System", "J_forward": r"$J_{\mathrm{F}}$",
            "J_forward_se": r"$\mathrm{SE}(J_{\mathrm{F}})$",
            "J_reverse": r"$J_{\mathrm{R}}$",
            "J_reverse_se": r"$\mathrm{SE}(J_{\mathrm{R}})$",
            "R_s": r"$R_{\mathrm{s}}$", "se_R_s": r"$\mathrm{SE}(R_{\mathrm{s}})$",
            "R": "$R$", "G_avg": r"$G_{\mathrm{avg}}$",
        },
    },
    "table3b_phase2_mirror_contrasts.md": {
        "headers": {"contrast": "Contrast", "estimate": "Estimate",
                    "se": r"$\mathrm{SE}$", "z": "$z$", "interpretation": "Interpretation"},
        "values": {
            "contrast": {
                "same-bias signed difference R_topo - R_triv":
                    r"Same-bias signed difference $R_{\mathrm{s,topo}} - R_{\mathrm{s,triv}}$",
                "mirror null R_topo + R_triv (unpaired SE)":
                    r"Mirror null $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}}$ (unpaired SE)",
                "mirror null R_topo + R_triv (paired by seed index)":
                    r"Mirror null $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}}$ (paired by seed index)",
            },
        },
    },
    "table4_phase2_lambdaD_sweep.md": {
        "headers": {
            "system": "System", "lamD": r"$\lambda_{\mathrm{D}}$",
            "J_F": r"$J_{\mathrm{F}}$", "J_F_se": r"$\mathrm{SE}(J_{\mathrm{F}})$",
            "J_R": r"$J_{\mathrm{R}}$", "J_R_se": r"$\mathrm{SE}(J_{\mathrm{R}})$",
            "R_s": r"$R_{\mathrm{s}}$", "R_s_se": r"$\mathrm{SE}(R_{\mathrm{s}})$",
            "R": "$R$", "G_avg": r"$G_{\mathrm{avg}}$",
        },
        "values": {"system": {"trivial": "trivial mirror"}},
    },
    "table5_phase3_transport.md": {
        "headers": {
            "system": "System", "J_forward": r"$J_{\mathrm{F}}$",
            "J_forward_se": r"$\mathrm{SE}(J_{\mathrm{F}})$",
            "J_reverse": r"$J_{\mathrm{R}}$",
            "J_reverse_se": r"$\mathrm{SE}(J_{\mathrm{R}})$",
            "R_s": r"$R_{\mathrm{s}}$", "se_R_s": r"$\mathrm{SE}(R_{\mathrm{s}})$",
            "ci95_low": "95% CI low", "ci95_high": "95% CI high",
            "G_avg": r"$G_{\mathrm{avg}}$",
            "exact_res_fwd_pct": "Exact residual forward (%)",
            "exact_res_rev_pct": "Exact residual reverse (%)",
        },
        "values": {"system": {"topo": "topological", "primary": "primary control"}},
    },
    "table6_phase3_mode_audit.md": {
        "headers": {
            "system": "System", "n_in_gap": r"$n_{\mathrm{gap}}$", "omega": r"$\omega$",
            "omega2": r"$\omega^2$", "ipr": r"$\mathrm{IPR}$", "xi": r"$\xi$",
            "p1": "$p_1$", "C1": "$C_1$", "side": "Side",
            "mass_left": r"$m_{\mathrm{L}}$", "mass_right": r"$m_{\mathrm{R}}$",
            "pin_left_1": r"$\kappa_1$", "pin_left_2": r"$\kappa_2$",
            "pin_right": r"$\kappa_{\mathrm{R}}$",
            "rms_force_L1": r"$F_{\mathrm{rms},\mathrm{L1}}$",
            "rms_force_L2": r"$F_{\mathrm{rms},\mathrm{L2}}$",
            "rms_force_R1": r"$F_{\mathrm{rms},\mathrm{R1}}$",
            "ldos_left_acoustic": "Left acoustic LDOS", "ldos_left_gap": "Left gap LDOS",
            "ldos_left_optical": "Left optical LDOS",
            "ldos_right_acoustic": "Right acoustic LDOS", "ldos_right_gap": "Right gap LDOS",
            "ldos_right_optical": "Right optical LDOS",
        },
        "values": {"system": {"topo": "topological", "primary": "primary control",
                              "triv_mirror": "trivial mirror", "pure_pin": "pure pinning"}},
    },
    "table7_phase4_norm_audit.md": {
        "headers": {"system": "System", "normalization": "Normalization",
                    "beta": r"$\beta$", "R_s": r"$R_{\mathrm{s}}$",
                    "se_R_s": r"$\mathrm{SE}(R_{\mathrm{s}})$",
                    "J_F": r"$J_{\mathrm{F}}$", "J_R": r"$J_{\mathrm{R}}$",
                    "G_avg": r"$G_{\mathrm{avg}}$"},
        "values": {
            "system": {"topo": "topological", "primary": "primary control"},
            "normalization": {
                "onsite": "on-site quartic", "bond_global": "bond, global RMS",
                "bond_boundary": "bond, boundary RMS", "bond_edge": "bond, edge-mode",
                "bond_energy": "bond, total energy",
            },
        },
    },
    "table8_phase5_disorder.md": {
        "headers": {"sigma": r"$\sigma$", "disorder_class": "Class",
                    "n_real": r"$N_{\mathrm{real}}$", "in_window_frac": "In-window fraction",
                    "ipr_mean": r"$\overline{\mathrm{IPR}}$",
                    "ipr_se": r"$\mathrm{SE}(\mathrm{IPR})$",
                    "delta_omega2_abs_mean": r"$\overline{\lvert\Delta\omega^2\rvert}$",
                    "chiral_residual_max": "Max chiral residual",
                    "R_s_mean": r"$\overline{R_{\mathrm{s}}}$",
                    "R_s_se": r"$\mathrm{SE}(R_{\mathrm{s}})$",
                    "ci95_low": "95% CI low", "ci95_high": "95% CI high",
                    "G_avg_mean": r"$\overline{G_{\mathrm{avg}}}$"},
        "values": {"disorder_class": {"sts": "STS", "onsite": "on-site"}},
    },
    "table8b_phase5_paired.md": {
        "headers": {"sigma": r"$\sigma$", "n_real": r"$N_{\mathrm{real}}$",
                    "mean": r"Mean $\Delta R_{\mathrm{s}}$", "se": r"$\mathrm{SE}$",
                    "ci95_low": "95% CI low", "ci95_high": "95% CI high",
                    "fraction_negative": "Fraction negative"},
    },
    "table9_phase6_dt.md": {
        "headers": {"dt": r"$\Delta t$", "system": "System", "R_s": r"$R_{\mathrm{s}}$",
                    "se_R_s": r"$\mathrm{SE}(R_{\mathrm{s}})$", "J_F": r"$J_{\mathrm{F}}$",
                    "J_F_se": r"$\mathrm{SE}(J_{\mathrm{F}})$", "J_R": r"$J_{\mathrm{R}}$",
                    "J_R_se": r"$\mathrm{SE}(J_{\mathrm{R}})$",
                    "G_avg": r"$G_{\mathrm{avg}}$",
                    "exact_res_fwd_pct": "Exact residual forward (%)",
                    "exact_res_rev_pct": "Exact residual reverse (%)",
                    "max_abs_exact_res_pct": "Max exact residual (%)"},
        "values": {"system": {"topo": "topological", "primary": "primary control"}},
    },
    "table10_validation_checks.md": {
        "headers": {"check": "Check", "system": "System", "condition": "Condition",
                    "n": "$n$", "value": "Value", "se": r"$\mathrm{SE}$", "note": "Note"},
        "values": {
            "system": {"topo": "topological", "primary": "primary control",
                       "trivial": "trivial mirror"},
            "condition": {
                "Phase II sweep, lamD=0": r"Phase II sweep, $\lambda_{\mathrm{D}} = 0$",
                "Phase III, lamD=0": r"Phase III, $\lambda_{\mathrm{D}} = 0$",
                "Phase V, ordered harmonic": "Phase V, ordered harmonic",
                "T_L=T_R=1, lamD=0.1": r"$T_{\mathrm{L}} = T_{\mathrm{R}} = 1$, $\lambda_{\mathrm{D}} = 0.1$",
                "dT=0.4, 10-seed rerun": r"$\Delta T = 0.4$, 10-seed rerun",
            },
            "note": {"R_s consistent with 0": r"$R_{\mathrm{s}}$ consistent with 0",
                     "J consistent with 0": "$J$ consistent with 0"},
        },
    },
}


def _format_float(v: float, floatfmt: str) -> str:
    if np.isnan(v):
        return "—"
    if np.isposinf(v):
        return r"$\infty$"
    if np.isneginf(v):
        return r"$-\infty$"
    txt = format(float(v), floatfmt)
    m = re.fullmatch(r"([+-]?\d+(?:\.\d+)?)e([+-]?\d+)", txt)
    if m:
        return rf"${m.group(1)}\times10^{{{int(m.group(2))}}}$"
    if re.fullmatch(r"[+-]?\d+(?:\.\d+)?", txt):
        return "$" + txt + "$"
    return txt


def _present_string(s: str) -> str:
    s = s.replace("BISL-SSH", "BISL–SSH")
    s = s.replace("\\lambda_D", "\\lambda_{\\mathrm{D}}")
    # Product notation such as "120 x 1.0e5 steps".
    s = re.sub(
        r"(\d+)\s+x\s+(\d+(?:\.\d+)?)e([+-]?\d+)",
        lambda m: rf"${m.group(1)}\times{m.group(2)}\times10^{{{int(m.group(3))}}}$",
        s,
    )
    s = re.sub(
        r"(\d+(?:\.\d+)?)e([+-]?\d+)",
        lambda m: rf"${m.group(1)}\times10^{{{int(m.group(2))}}}$",
        s,
    )
    def fix_math(m: re.Match[str]) -> str:
        x = m.group(1)
        x = x.replace("\\lambda_D", "\\lambda_{\\mathrm{D}}")
        x = re.sub(r"\s*=\s*", " = ", x)
        x = re.sub(r"\s*(\\pm|\\times|\\approx|\\le|\\ge|\\ne)\s*", r" \1 ", x)
        return "$" + x.strip() + "$"
    s = re.sub(r"\$([^$]*)\$", fix_math, s)
    if re.fullmatch(r"[0-9eE+\-−.,()/\s%^×±{}]+", s) and re.search(r"\d", s):
        body = s.replace("−", "-").replace("±", r"\pm ").replace("×", r"\times ").replace("%", r"\%")
        body = re.sub(r"\s+", " ", body).strip()
        body = re.sub(r"\s*(\\pm|\\times)\s*", r" \1 ", body)
        return "$" + body + "$"
    return s


def md_table(df: pd.DataFrame, path: Path, floatfmt: str = ".4g"):
    """Write a GitHub-flavoured Markdown table with typeset headers."""
    spec = TABLE_SPECS.get(path.name, {})
    headers = spec.get("headers", {})
    value_maps = spec.get("values", {})
    cols = list(df.columns)
    lines = ["| " + " | ".join(headers.get(c, c) for c in cols) + " |",
             "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, (float, np.floating)):
                vals.append(_format_float(float(v), floatfmt))
            elif isinstance(v, (int, np.integer)) and not isinstance(v, bool):
                vals.append(f"${int(v)}$")
            else:
                s = str(v)
                s = value_maps.get(c, {}).get(s, s)
                vals.append(_present_string(s))
        lines.append("| " + " | ".join(vals) + " |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Figure 1: model, edge modes, winding
# ---------------------------------------------------------------------------
def figure1():
    p1 = load("phase1_summary.json")
    mm = load("phase3_mode_matching.json")["rows"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.45), constrained_layout=True)

    ax = axes[0]
    t1, t2 = 0.5, 2.0
    k = np.linspace(-np.pi, np.pi, 801)
    s = t1 + t2
    disc = np.clip(s * s - 4.0 * t1 * t2 * np.sin(k / 2.0) ** 2, 0.0, None)
    wlo = np.sqrt(s - np.sqrt(disc))
    whi = np.sqrt(s + np.sqrt(disc))
    ax.plot(k, wlo, color=BLUE, label="acoustic")
    ax.plot(k, whi, color=BLUE, label="optical")
    ax.axhspan(1.0, 2.0, color="0.88", zorder=0)
    ax.axhline(np.sqrt(2.5), color=ORANGE, ls="--", lw=1.1)
    ax.plot([0.0], [np.sqrt(2.5)], marker="*", ms=9, color=ORANGE, ls="none",
            label=r"edge mode $\omega = \sqrt{2.5}$")
    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(0, 2.35)
    ax.set_xticks([-np.pi, 0, np.pi])
    ax.set_xticklabels([r"$-\pi$", "0", r"$\pi$"])
    ax.set_xlabel(r"Bloch wavevector $k$")
    ax.set_ylabel(r"Frequency $\omega$")
    ax.set_title("BISL dispersion")
    ax.legend(loc="upper right", frameon=False, handlelength=1.5)
    ax.grid(alpha=0.25)
    panel(ax, "a")

    ax = axes[1]
    n = np.arange(1, 21)
    p_t = np.asarray(mm["topo_ref"]["diag"]["modes"][0]["p"], dtype=float)
    p_v = np.asarray(mm["triv_mirror"]["diag"]["modes"][0]["p"], dtype=float)
    ax.semilogy(n, np.maximum(p_t, 1e-12), "-o", color=BLUE, ms=3.2,
                label=r"$\nu=1$ (left edge)")
    ax.semilogy(n, np.maximum(p_v, 1e-12), "--s", color=ORANGE, ms=3.0,
                label=r"$\nu=0$ mirror (right edge)")
    ax.set_ylim(1e-8, 2.0)
    ax.set_xlim(0.5, 20.5)
    ax.set_xlabel("Site index $n$")
    ax.set_ylabel(r"Mode weight $p_n$")
    ax.set_title(r"$N = 20$ in-gap mode")
    ax.legend(loc="lower left", frameon=False)
    ax.grid(alpha=0.25, which="both")
    panel(ax, "b")

    ax = axes[2]
    for (ta, tb, col, ls, lab) in ((0.5, 2.0, BLUE, "-", r"$t_2 > t_1$: $\nu = 1$"),
                                   (2.0, 0.5, ORANGE, "--", r"$t_1 > t_2$: $\nu = 0$")):
        q = ta + tb * np.exp(-1j * k)
        ax.plot(q.real, q.imag, color=col, ls=ls, label=lab)
    ax.plot([0], [0], marker="+", color="k", ms=8, mew=1.4)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$\mathrm{Re}\,q(k)$")
    ax.set_ylabel(r"$\mathrm{Im}\,q(k)$")
    ax.set_title("Winding of $q(k)$")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.25)
    panel(ax, "c")

    save_fig(fig, "fig1_model_topology")


# ---------------------------------------------------------------------------
# Figure 2: Phase II baseline and lambda_D sweep
# ---------------------------------------------------------------------------
def figure2():
    sweep = load("phase2_lambdaD_sweep.json")["rows"]
    base = load("phase2_baseline_summary.json")
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), constrained_layout=True)

    ax = axes[0, 0]
    for sysname, col, mk, lab in (("topological", BLUE, "o", "topological"),
                                  ("trivial", ORANGE, "s", "trivial mirror")):
        sub = [r for r in sweep if r["system"] == sysname]
        ax.errorbar([r["lamD"] for r in sub], [r["R_s"] for r in sub],
                    yerr=[r["R_s_se"] for r in sub], marker=mk, color=col,
                    label=lab)
    ax.axhline(0, color="0.4", lw=0.8)
    ax.set_xlabel(r"On-site quartic strength $\lambda_{\mathrm{D}}$")
    ax.set_ylabel(r"Signed rectification $R_{\mathrm{s}}$")
    ax.set_title(r"Rectification vs anharmonicity ($n=3$)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    panel(ax, "a")

    ax = axes[0, 1]
    for sysname, col, mk, lab in (("topological", BLUE, "o", "topological"),
                                  ("trivial", ORANGE, "s", "trivial mirror")):
        sub = [r for r in sweep if r["system"] == sysname]
        ax.errorbar([r["lamD"] for r in sub], [r["G_avg"] * 1e3 for r in sub],
                    yerr=[0.5 * (r["J_F_se"] + r["J_R_se"]) / 1.0 * 1e3 for r in sub],
                    marker=mk, color=col, label=lab)
    ax.set_xlabel(r"On-site quartic strength $\lambda_{\mathrm{D}}$")
    ax.set_ylabel(r"$G_{\mathrm{avg}}$ ($10^{-3}$)")
    ax.set_title("Average conductance")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    panel(ax, "b")

    ax = axes[1, 0]
    names = ["topological", "trivial"]
    vals = [base[k]["R_s"] for k in names]
    errs = [base[k]["se_R_s"] for k in names]
    ax.bar([0, 1], vals, yerr=errs, width=0.55, color=[BLUE, ORANGE],
           capsize=3, edgecolor="k", linewidth=0.5)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["topological", "trivial mirror"])
    ax.set_ylabel(r"Signed $R_{\mathrm{s}}$")
    ax.set_ylim(-0.023, 0.035)
    ax.set_title(r"Baseline $R_{\mathrm{s}}$ ($n = 8$)")
    ax.text(0.02, 0.94, r"mirror null: $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}} = +0.0067 \pm 0.0121$",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.8)
    ax.grid(alpha=0.25, axis="y")
    panel(ax, "c")

    ax = axes[1, 1]
    x = np.arange(2)
    width = 0.34
    jf = [base[k]["J_F"] * 1e3 for k in names]
    jr = [base[k]["J_R"] * 1e3 for k in names]
    ax.bar(x - width / 2, jf, width, color=BLUE, edgecolor="k", linewidth=0.5,
           label=r"$|J_{\mathrm{F}}|$")
    ax.bar(x + width / 2, jr, width, color=SKY, edgecolor="k", linewidth=0.5,
           label=r"$|J_{\mathrm{R}}|$")
    ax.set_xticks(x)
    ax.set_xticklabels(["topological", "trivial mirror"])
    ax.set_ylabel(r"Current magnitude ($10^{-3}$)")
    ax.set_title("Baseline current magnitudes")
    ax.set_ylim(0, 2.6)
    ax.legend(frameon=False, loc="lower right", ncol=2)
    ax.grid(alpha=0.25, axis="y")
    panel(ax, "d")

    save_fig(fig, "fig2_phase2_baseline")


# ---------------------------------------------------------------------------
# Figure 3: Phase III revalidation and confound audit
# ---------------------------------------------------------------------------
def figure3():
    p3 = load("phase3_revalidation.json")
    tr = p3["transport"]
    boot = p3["bootstrap"]
    audit = p3["mode_audit"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), constrained_layout=True)

    ax = axes[0]
    vals = [tr["topo"]["R_s"], tr["primary"]["R_s"]]
    lo = [vals[0] - boot["topo"]["ci95"][0], vals[1] - boot["primary"]["ci95"][0]]
    hi = [boot["topo"]["ci95"][1] - vals[0], boot["primary"]["ci95"][1] - vals[1]]
    ax.bar([0, 1], vals, yerr=[lo, hi], width=0.55, color=[BLUE, ORANGE],
           capsize=3, edgecolor="k", linewidth=0.5)
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["topological", "primary\ncontrol"])
    ax.set_ylabel(r"Signed $R_{\mathrm{s}}$")
    ax.set_ylim(-0.03, 0.205)
    ax.set_title("Revalidated rectification")
    ax.text(0.5, 0.95, r"$\Delta R = -0.1769 \pm 0.0051$", transform=ax.transAxes,
            ha="center", va="top", fontsize=7.5)
    ax.grid(alpha=0.25, axis="y")
    panel(ax, "a")

    ax = axes[1]
    sites = ["L1", "L2", "L3", "L4", "R1"]
    topo_f = audit["topo"]["rms_onsite_left_4"] + [audit["topo"]["rms_onsite_right"]]
    prim_f = audit["primary"]["rms_onsite_left_4"] + [audit["primary"]["rms_onsite_right"]]
    x = np.arange(len(sites))
    ax.bar(x - 0.18, topo_f, 0.36, color=BLUE, edgecolor="k", linewidth=0.5,
           label="topological")
    ax.bar(x + 0.18, prim_f, 0.36, color=ORANGE, edgecolor="k", linewidth=0.5,
           label="primary control")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(sites)
    ax.set_ylabel(r"RMS on-site force $F_{\mathrm{rms}}$")
    ax.set_ylim(0.1, 90)
    ax.set_title("Boundary nonlinear force")
    ax.legend(frameon=False, loc="upper right")
    ax.grid(alpha=0.25, axis="y", which="both")
    panel(ax, "b")

    ax = axes[2]
    cats = ["L acoustic", "L gap", "L optical", "R acoustic", "R gap", "R optical"]
    def ldos(a):
        return [a["ldos_left"]["acoustic"], a["ldos_left"]["gap"],
                a["ldos_left"]["optical"], a["ldos_right"]["acoustic"],
                a["ldos_right"]["gap"], a["ldos_right"]["optical"]]
    tv, pv = ldos(audit["topo"]), ldos(audit["primary"])
    x = np.arange(len(cats))
    ax.bar(x - 0.18, tv, 0.36, color=BLUE, edgecolor="k", linewidth=0.5,
           label="topological")
    ax.bar(x + 0.18, pv, 0.36, color=ORANGE, edgecolor="k", linewidth=0.5,
           label="primary control")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, rotation=35, ha="right")
    ax.set_ylabel("Boundary LDOS weight")
    ax.set_title("Boundary spectral weight")
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, loc="upper left")
    ax.grid(alpha=0.25, axis="y")
    panel(ax, "c")

    save_fig(fig, "fig3_phase3_control_audit")


# ---------------------------------------------------------------------------
# Figure 4: Phase IV normalization audit
# ---------------------------------------------------------------------------
def figure4():
    p4 = load("phase4_norm_audit.json")
    res = p4["results"]
    norms = p4["normalizations"]
    labels = ["On-site", "Bond\nglobal", "Bond\nboundary", "Bond\nedge", "Bond\nenergy"]
    keys = ["onsite", "bond_global", "bond_boundary", "bond_edge", "bond_energy"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)

    ax = axes[0]
    x = np.arange(len(keys))
    tv = [res["topo"][k]["R_s"] for k in keys]
    te = [res["topo"][k]["se_R_s"] for k in keys]
    pv = [res["primary"][k]["R_s"] for k in keys]
    pe = [res["primary"][k]["se_R_s"] for k in keys]
    ax.bar(x - 0.18, tv, 0.36, yerr=te, color=BLUE, edgecolor="k", linewidth=0.5,
           capsize=2.5, label="topological")
    ax.bar(x + 0.18, pv, 0.36, yerr=pe, color=ORANGE, edgecolor="k", linewidth=0.5,
           capsize=2.5, label="primary control")
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"Signed $R_{\mathrm{s}}$")
    ax.set_ylim(-0.045, 0.215)
    ax.set_title("On-site vs four bond-anharmonicity models", fontsize=8.0)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(alpha=0.25, axis="y")
    panel(ax, "a")

    ax = axes[1]
    bkeys = ["bond_global", "bond_boundary", "bond_edge", "bond_energy"]
    nkeys = ["beta_global", "beta_boundary", "beta_edge", "beta_energy"]
    blabels = ["global", "boundary", "edge", "energy"]
    x = np.arange(len(bkeys))
    bt = [norms["topo"][k] for k in nkeys]
    bp = [norms["primary"][k] for k in nkeys]
    ax.bar(x - 0.18, bt, 0.36, color=BLUE, edgecolor="k", linewidth=0.5,
           label="topological")
    ax.bar(x + 0.18, bp, 0.36, color=ORANGE, edgecolor="k", linewidth=0.5,
           label="primary control")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 30)
    ax.set_xticks(x)
    ax.set_xticklabels(blabels)
    ax.set_ylabel(r"Matched bond coefficient $\beta$")
    ax.set_title("Normalization depends on system and criterion")
    ax.legend(frameon=False, loc="upper left")
    for i, (a, b) in enumerate(zip(bt, bp)):
        ax.text(i - 0.18, a * 1.12, f"{a:.2f}", ha="center", va="bottom", fontsize=6.5)
        ax.text(i + 0.18, b * 1.12, f"{b:.2f}", ha="center", va="bottom", fontsize=6.5)
    ax.grid(alpha=0.25, axis="y", which="both")
    panel(ax, "b")

    save_fig(fig, "fig4_phase4_normalization")


# ---------------------------------------------------------------------------
# Figure 5: Phase V disorder robustness
# ---------------------------------------------------------------------------
def figure5():
    p5 = load("phase5_disorder_expanded.json")
    sig = np.array(p5["meta"]["sigmas"], dtype=float)
    loc = p5["localization_robustness"]
    rect = p5["rectification_robustness"]
    paired = p5["paired_onsite_minus_sts"]
    ordered = p5["meta"]["ordered_anharm_R_s"]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.5), constrained_layout=True)

    ax = axes[0, 0]
    for cls, col, mk, lab in (("sts", BLUE, "o", "STS (chiral-preserving)"),
                              ("onsite", ORANGE, "s", "on-site (chiral-breaking)")):
        y = [loc[f"sigma={s:.1f}"][cls]["delta_omega2_abs_mean"] for s in sig]
        e = [loc[f"sigma={s:.1f}"][cls]["delta_omega2_abs_std"] / np.sqrt(32) for s in sig]
        ax.errorbar(sig, y, yerr=e, marker=mk, color=col, label=lab)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Mean $|\Delta\omega^2|$")
    ax.set_title(r"Edge-mode spectral pinning ($N_{\mathrm{real}} = 32$)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    panel(ax, "a")

    ax = axes[0, 1]
    for cls, col, mk, lab in (("sts", BLUE, "o", "STS"), ("onsite", ORANGE, "s", "on-site")):
        y = [loc[f"sigma={s:.1f}"][cls]["ipr_mean"] for s in sig]
        e = [loc[f"sigma={s:.1f}"][cls]["ipr_se"] for s in sig]
        ax.errorbar(sig, y, yerr=e, marker=mk, color=col, label=lab)
    ax.axhline(0.8823529411780755, color="k", ls="--", lw=1.0, label="ordered")
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel("Edge-mode IPR")
    ax.set_title("Localization robustness")
    ax.legend(frameon=False, loc="lower left")
    ax.grid(alpha=0.25)
    panel(ax, "b")

    ax = axes[1, 0]
    for cls, col, mk, lab in (("sts", BLUE, "o", "STS"), ("onsite", ORANGE, "s", "on-site")):
        y = np.array([rect[f"sigma={s:.1f}"][cls]["R_s_mean"] for s in sig])
        lo = np.array([y[i] - rect[f"sigma={sig[i]:.1f}"][cls]["ci95"][0] for i in range(len(sig))])
        hi = np.array([rect[f"sigma={sig[i]:.1f}"][cls]["ci95"][1] - y[i] for i in range(len(sig))])
        ax.errorbar(sig, y, yerr=[lo, hi], marker=mk, color=col, label=lab)
    ax.axhline(ordered, color="k", ls="--", lw=1.0, label="ordered baseline")
    ax.axhline(0, color="0.5", lw=0.7)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Signed $R_{\mathrm{s}}$")
    ax.set_title("Rectification robustness (95% CI)")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(alpha=0.25)
    panel(ax, "c")

    ax = axes[1, 1]
    y = np.array([paired[f"sigma={s:.1f}"]["mean"] for s in sig])
    lo = np.array([y[i] - paired[f"sigma={sig[i]:.1f}"]["ci95"][0] for i in range(len(sig))])
    hi = np.array([paired[f"sigma={sig[i]:.1f}"]["ci95"][1] - y[i] for i in range(len(sig))])
    ax.errorbar(sig, y, yerr=[lo, hi], marker="D", color=GREEN,
                label=r"on-site $-$ STS")
    ax.axhline(0, color="0.3", ls="--", lw=0.9)
    ax.set_xlabel(r"Disorder strength $\sigma$")
    ax.set_ylabel(r"Paired $\Delta R_{\mathrm{s}}$")
    ax.set_title("Paired disorder-class difference")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    panel(ax, "d")

    save_fig(fig, "fig5_phase5_disorder")


# ---------------------------------------------------------------------------
# Figure 6: Phase VI timestep convergence and energy balance
# ---------------------------------------------------------------------------
def figure6():
    p6 = load("phase6_dt_validation.json")
    dts = np.array(p6["meta"]["dts"], dtype=float)
    by = p6["by_dt"]
    keys = [f"{d:.5g}" for d in dts]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.55), constrained_layout=True)

    ax = axes[0]
    for sysname, col, mk, lab in (("topo", BLUE, "o", "topological"),
                                  ("primary", ORANGE, "s", "primary control")):
        y = [by[k][sysname]["R_s"] for k in keys]
        e = [by[k][sysname]["se_R_s"] for k in keys]
        ax.errorbar(dts, y, yerr=e, marker=mk, color=col, label=lab)
    ax.axhline(0, color="0.4", lw=0.8)
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(mticker.FixedLocator(dts))
    ax.xaxis.set_major_formatter(mticker.FixedFormatter([f"{d:g}" for d in dts]))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.invert_xaxis()
    ax.set_xlabel(r"Timestep $\Delta t$ (finer $\rightarrow$)")
    ax.set_ylabel(r"Signed $R_{\mathrm{s}}$")
    ax.set_title("Rectification vs timestep")
    ax.legend(frameon=False, loc="center right")
    ax.grid(alpha=0.25, which="major")
    panel(ax, "a", x=-0.18, y=1.13)

    ax = axes[1]
    for sysname, col, mk, lab in (("topo", BLUE, "o", "topological"),
                                  ("primary", ORANGE, "s", "primary control")):
        y = []
        for k in keys:
            e = by[k][sysname]
            y.append(max(abs(e["fwd"]["rel_exact_res_pct"]),
                         abs(e["rev"]["rel_exact_res_pct"])))
        ax.loglog(dts, y, marker=mk, color=col, label=lab)
    ax.xaxis.set_major_locator(mticker.FixedLocator(dts))
    ax.xaxis.set_major_formatter(mticker.FixedFormatter([f"{d:g}" for d in dts]))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.invert_xaxis()
    ax.set_xlabel(r"Timestep $\Delta t$ (finer $\rightarrow$)")
    ax.set_ylabel("Max relative residual (%)")
    ax.set_title("Energy-balance residual")
    ax.legend(frameon=False, loc="lower left")
    ax.grid(alpha=0.25, which="major")
    panel(ax, "b", x=-0.18, y=1.13)

    ax = axes[2]
    for sysname, col, lab in (("topo", BLUE, "topological"),
                              ("primary", ORANGE, "primary control")):
        jf = [by[k][sysname]["fwd"]["J"] * 1e3 for k in keys]
        jr = [abs(by[k][sysname]["rev"]["J"]) * 1e3 for k in keys]
        ax.plot(dts, jf, "-o", color=col, label=lab + r" $|J_{\mathrm{F}}|$")
        ax.plot(dts, jr, "--s", color=col, alpha=0.75, label=lab + r" $|J_{\mathrm{R}}|$")
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(mticker.FixedLocator(dts))
    ax.xaxis.set_major_formatter(mticker.FixedFormatter([f"{d:g}" for d in dts]))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.invert_xaxis()
    ax.set_xlabel(r"Timestep $\Delta t$ (finer $\rightarrow$)")
    ax.set_ylabel(r"Current magnitude ($10^{-3}$)")
    ax.set_title("Current stability")
    ax.legend(frameon=False, fontsize=6.6, ncol=1, loc="lower left")
    ax.grid(alpha=0.25, which="major")
    panel(ax, "c", x=-0.18, y=1.13)

    save_fig(fig, "fig6_phase6_convergence")


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def tables():
    # Table 1: protocols
    rows = [
        dict(Phase="I", System="BISL harmonic", N="20, 21", Potential="harmonic",
             dt="—", Equilibration="—", Production="—", Seeds="—",
             Integrator="exact diagonalization",
             Notes="BISL-SSH mapping, winding, edge modes"),
        dict(Phase="II", System="BISL baseline", N="20", Potential=r"on-site quartic, $\lambda_D=0.1$",
             dt="0.05", Equilibration="2.0e7 steps", Production="120 x 1.0e5 steps",
             Seeds="8/dir", Integrator="BAOAB, fastmath=True",
             Notes="topological and trivial mirror"),
        dict(Phase="II", System="BISL sweep", N="20", Potential=r"on-site quartic, $\lambda_D=0$ to $0.4$",
             dt="0.05", Equilibration="1.5e7 steps", Production="80 x 1.0e5 steps",
             Seeds="3/dir", Integrator="BAOAB, fastmath=True",
             Notes="harmonic limit and anharmonicity trend"),
        dict(Phase="III", System="BISL paired", N="20", Potential=r"on-site quartic, $\lambda_D=0.1$",
             dt="0.05", Equilibration="2.0e7 steps", Production="120 x 1.0e5 steps",
             Seeds="32/dir (topo, primary); 16/dir (other controls)",
             Integrator="BAOAB, fastmath=True",
             Notes="original control comparison"),
        dict(Phase="III-r", System="BISL paired revalidation", N="20",
             Potential=r"on-site quartic, $\lambda_D=0.1$", dt="0.025",
             Equilibration="3.0e5 time", Production="6.0e5 time, 120 blocks",
             Seeds="32/dir", Integrator="BAOAB, fastmath=False, exact OU work",
             Notes="used for final transport and boundary audit"),
        dict(Phase="IV", System="BISL anharmonicity", N="20",
             Potential="on-site or bond cubic/quartic", dt="0.05",
             Equilibration="2.0e7 steps", Production="120 x 1.0e5 steps",
             Seeds="24/dir (topo); 16/dir (primary)", Integrator="BAOAB, fastmath=True",
             Notes="original model comparison"),
        dict(Phase="IV-a", System="BISL normalization audit", N="20",
             Potential="on-site or bond quartic", dt="0.025",
             Equilibration="2.0e5 time", Production="4.0e5 time, 80 blocks",
             Seeds="16/dir", Integrator="BAOAB, fastmath=False",
             Notes="four per-system normalizations"),
        dict(Phase="V", System="Mechanical SSH", N="19",
             Potential=r"on-site quartic, $\lambda_D=0.1$", dt="0.05",
             Equilibration="5.0e5 time (pilot); 2.5e5 time (new)",
             Production="5.0e5 time (pilot); 2.5e5 time (new)",
             Seeds="4/dir (pilot); 2/dir (new); 32 realizations",
             Integrator="BAOAB, fastmath=True",
             Notes="STS and on-site disorder; NNN harmonic only"),
        dict(Phase="VI", System="BISL convergence", N="20",
             Potential=r"on-site quartic, $\lambda_D=0.1$", dt="0.05",
             Equilibration="2.0e7 or 4.0e7 steps", Production="120 or 240 x 1.0e5 steps",
             Seeds="4/dir", Integrator="BAOAB, fastmath=True",
             Notes="block averaging, drift, equilibration, averaging interval"),
        dict(Phase="VI-dt", System="BISL timestep validation", N="20",
             Potential=r"on-site quartic, $\lambda_D=0.1$",
             dt="0.05, 0.025, 0.0125, 0.00625",
             Equilibration="3.0e5 time", Production="3.0e5 time, 100 blocks",
             Seeds="8/dir", Integrator="BAOAB, fastmath=False, exact OU work",
             Notes="energy balance and timestep refinement"),
    ]
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table1_protocols.csv", index=False)
    md_table(df, TAB / "table1_protocols.md")

    # Table 2: topology diagnostics
    p1 = load("phase1_summary.json")
    rows = []
    for cfg, e in p1.items():
        if not e["edge_modes"]:
            rows.append(dict(config=cfg, N=e["N"], m1=e["m1"], m2=e["m2"],
                             t1=e["t1"], t2=e["t2"], nu=e["nu"],
                             nu_analytic=e["nu_analytic"], gap_lo=e["gap"]["lo"],
                             gap_hi=e["gap"]["hi"], n_edge=e["n_edge"],
                             mode_index="—", omega2=np.nan, omega=np.nan,
                             ipr=np.nan, xi_left=np.nan, xi_right=np.nan,
                             edge_weight_left=np.nan, edge_weight_right=np.nan,
                             side="—"))
        else:
            for j, m in enumerate(e["edge_modes"]):
                rows.append(dict(config=cfg, N=e["N"], m1=e["m1"], m2=e["m2"],
                                 t1=e["t1"], t2=e["t2"], nu=e["nu"],
                                 nu_analytic=e["nu_analytic"], gap_lo=e["gap"]["lo"],
                                 gap_hi=e["gap"]["hi"], n_edge=e["n_edge"],
                                 mode_index=j + 1, omega2=m["omega2"], omega=m["omega"],
                                 ipr=m["ipr"], xi_left=m["xi_left"], xi_right=m["xi_right"],
                                 edge_weight_left=m["edge_weight_left"],
                                 edge_weight_right=m["edge_weight_right"], side=m["side"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table2_topology_diagnostics.csv", index=False)
    md_table(df, TAB / "table2_topology_diagnostics.md")

    # Table 3: Phase II baseline and mirror contrasts
    b = load("phase2_baseline_summary.json")
    rows = []
    for name, label in (("topological", "topological"), ("trivial", "trivial mirror")):
        e = b[name]
        rows.append(dict(system=label, J_forward=e["J_forward"], J_forward_se=e["J_forward_se"],
                         J_reverse=e["J_reverse"], J_reverse_se=e["J_reverse_se"],
                         R_s=e["R_s"], se_R_s=e["se_R_s"], R=e["R"], G_avg=e["G_avg"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table3_phase2_baseline.csv", index=False)
    md_table(df, TAB / "table3_phase2_baseline.md")

    # Mirror contrasts computed from raw per-seed currents.
    raw = pd.read_csv(RAW / "phase2_baseline_raw.csv")
    raw["idx"] = raw["seed"] % 100
    piv = raw.pivot_table(index="idx", columns=["system", "direction"], values="J_signed")
    tf, tr = piv[("topological", "forward")], piv[("topological", "reverse")]
    vf, vr = piv[("trivial", "forward")], piv[("trivial", "reverse")]
    def Rs(a, b):
        return (np.abs(a) - np.abs(b)) / (np.abs(a) + np.abs(b))
    rt, rv = Rs(tf, tr), Rs(vf, vr)
    # Unpaired contrasts use the summary-level delta-method errors reported in
    # phase2_baseline_summary.json. The paired mirror contrast uses the raw seeds.
    same_bias = b["topological"]["R_s"] - b["trivial"]["R_s"]
    same_bias_se = np.hypot(b["topological"]["se_R_s"], b["trivial"]["se_R_s"])
    mirror_sum = b["topological"]["R_s"] + b["trivial"]["R_s"]
    mirror_sum_se = same_bias_se
    paired_mirror = (rt + rv).mean()
    paired_mirror_se = (rt + rv).std(ddof=1) / np.sqrt(len(rt))
    rows = [
        dict(contrast="same-bias signed difference R_topo - R_triv", estimate=same_bias,
             se=same_bias_se, z=same_bias / same_bias_se,
             interpretation="not the mirror null; includes orientation/sign"),
        dict(contrast="mirror null R_topo + R_triv (unpaired SE)", estimate=mirror_sum,
             se=mirror_sum_se, z=mirror_sum / mirror_sum_se,
             interpretation="consistent with zero"),
        dict(contrast="mirror null R_topo + R_triv (paired by seed index)", estimate=paired_mirror,
             se=paired_mirror_se, z=paired_mirror / paired_mirror_se,
             interpretation="consistent with zero"),
    ]
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table3b_phase2_mirror_contrasts.csv", index=False)
    md_table(df, TAB / "table3b_phase2_mirror_contrasts.md")

    # Table 4: lambda_D sweep
    sw = load("phase2_lambdaD_sweep.json")["rows"]
    df = pd.DataFrame(sw)
    df.to_csv(TAB / "table4_phase2_lambdaD_sweep.csv", index=False)
    md_table(df, TAB / "table4_phase2_lambdaD_sweep.md")

    # Table 5: Phase III transport
    p3 = load("phase3_revalidation.json")
    rows = []
    for s in ("topo", "primary"):
        e = p3["transport"][s]
        bt = p3["bootstrap"][s]
        rows.append(dict(system=s, J_forward=e["fwd"]["J"], J_forward_se=e["fwd"]["se"],
                         J_reverse=e["rev"]["J"], J_reverse_se=e["rev"]["se"],
                         R_s=e["R_s"], se_R_s=e["se_R_s"],
                         ci95_low=bt["ci95"][0], ci95_high=bt["ci95"][1],
                         G_avg=e["G_avg"],
                         exact_res_fwd_pct=e["fwd"]["rel_exact_res_pct"],
                         exact_res_rev_pct=e["rev"]["rel_exact_res_pct"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table5_phase3_transport.csv", index=False)
    md_table(df, TAB / "table5_phase3_transport.md")

    # Table 6: Phase III mode and boundary audit
    rows = []
    for s in ("topo", "primary", "triv_mirror", "pure_pin"):
        a = p3["mode_audit"][s]
        rows.append(dict(
            system=s, n_in_gap=a["n_in_gap"], omega=a["omega"], omega2=a["omega2"],
            ipr=a["ipr"], xi=a["xi"], p1=a["p1"], C1=a["C1"], side=a["side"],
            mass_left=a["mass_left"], mass_right=a["mass_right"],
            pin_left_1=a["pinning_left_2"][0], pin_left_2=a["pinning_left_2"][1],
            pin_right=a["pinning_right"],
            rms_force_L1=a["rms_onsite_left_4"][0], rms_force_L2=a["rms_onsite_left_4"][1],
            rms_force_R1=a["rms_onsite_right"],
            ldos_left_acoustic=a["ldos_left"]["acoustic"],
            ldos_left_gap=a["ldos_left"]["gap"],
            ldos_left_optical=a["ldos_left"]["optical"],
            ldos_right_acoustic=a["ldos_right"]["acoustic"],
            ldos_right_gap=a["ldos_right"]["gap"],
            ldos_right_optical=a["ldos_right"]["optical"],
        ))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table6_phase3_mode_audit.csv", index=False)
    md_table(df, TAB / "table6_phase3_mode_audit.md")

    # Table 7: Phase IV normalization audit
    p4 = load("phase4_norm_audit.json")
    rows = []
    for s in ("topo", "primary"):
        for norm in ("onsite", "bond_global", "bond_boundary", "bond_edge", "bond_energy"):
            e = p4["results"][s][norm]
            beta = 0.0 if norm == "onsite" else p4["normalizations"][s]["beta_" + norm.removeprefix("bond_")]
            rows.append(dict(system=s, normalization=norm, beta=beta,
                             R_s=e["R_s"], se_R_s=e["se_R_s"],
                             J_F=e["J_F"], J_R=e["J_R"], G_avg=e["G_avg"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table7_phase4_norm_audit.csv", index=False)
    md_table(df, TAB / "table7_phase4_norm_audit.md")

    # Table 8: Phase V disorder
    p5 = load("phase5_disorder_expanded.json")
    rows = []
    for sigma in p5["meta"]["sigmas"]:
        sk = f"sigma={sigma:.1f}"
        for cls in ("sts", "onsite"):
            l = p5["localization_robustness"][sk][cls]
            r = p5["rectification_robustness"][sk][cls]
            rows.append(dict(sigma=sigma, disorder_class=cls, n_real=l["n_real"],
                             in_window_frac=l["in_window_frac"], ipr_mean=l["ipr_mean"],
                             ipr_se=l["ipr_se"],
                             delta_omega2_abs_mean=l["delta_omega2_abs_mean"],
                             chiral_residual_max=l["chiral_residual_max"],
                             R_s_mean=r["R_s_mean"], R_s_se=r["R_s_se"],
                             ci95_low=r["ci95"][0], ci95_high=r["ci95"][1],
                             G_avg_mean=r["G_avg_mean"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table8_phase5_disorder.csv", index=False)
    md_table(df, TAB / "table8_phase5_disorder.md")

    rows = []
    for sigma in p5["meta"]["sigmas"]:
        sk = f"sigma={sigma:.1f}"
        e = p5["paired_onsite_minus_sts"][sk]
        rows.append(dict(sigma=sigma, n_real=e["n_real"], mean=e["mean"], se=e["se"],
                         ci95_low=e["ci95"][0], ci95_high=e["ci95"][1],
                         fraction_negative=e["p_less_zero"]))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table8b_phase5_paired.csv", index=False)
    md_table(df, TAB / "table8b_phase5_paired.md")

    # Table 9: Phase VI dt validation
    p6 = load("phase6_dt_validation.json")
    rows = []
    for dt in p6["meta"]["dts"]:
        k = f"{dt:.5g}"
        for s in ("topo", "primary"):
            e = p6["by_dt"][k][s]
            rows.append(dict(dt=dt, system=s, R_s=e["R_s"], se_R_s=e["se_R_s"],
                             J_F=e["fwd"]["J"], J_F_se=e["fwd"]["se"],
                             J_R=e["rev"]["J"], J_R_se=e["rev"]["se"],
                             G_avg=e["G_avg"],
                             exact_res_fwd_pct=e["fwd"]["rel_exact_res_pct"],
                             exact_res_rev_pct=e["rev"]["rel_exact_res_pct"],
                             max_abs_exact_res_pct=max(abs(e["fwd"]["rel_exact_res_pct"]),
                                                       abs(e["rev"]["rel_exact_res_pct"]))))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table9_phase6_dt.csv", index=False)
    md_table(df, TAB / "table9_phase6_dt.md")

    # Table 10: validation checks
    p2v = load("phase2_validation.json")
    p3p = load("phase3_paired_nemd.json")["summary"]
    p4b = load("phase4_bond_anharm.json")["summary"]
    p5o = load("phase5_disorder.json")["transport"]
    sw = load("phase2_lambdaD_sweep.json")["rows"]
    rows = []
    for r in sw:
        if r["lamD"] == 0.0:
            rows.append(dict(check="harmonic reciprocity", system=r["system"],
                             condition="Phase II sweep, lamD=0", n=3,
                             value=r["R_s"], se=r["R_s_se"], note="R_s consistent with 0"))
    for s in ("topo", "primary"):
        e = p3p["lamD=0"][s]
        rows.append(dict(check="harmonic reciprocity", system=s,
                         condition="Phase III, lamD=0", n=8,
                         value=e["R_s"], se=e["se_R_s"], note="R_s consistent with 0"))
    for s in ("topo", "primary"):
        e = p4b[f"{s}_harmonic"]
        rows.append(dict(check="harmonic reciprocity", system=s,
                         condition="Phase IV, harmonic", n=e["seeds"],
                         value=e["R_s"], se=e["se_R_s"], note="R_s consistent with 0"))
    e = p5o["ordered_harmonic"]
    rows.append(dict(check="harmonic reciprocity", system="mechanical SSH",
                     condition="Phase V, ordered harmonic", n=8,
                     value=e["R_s"], se=e["se_R_s"], note="R_s consistent with 0"))
    rows.append(dict(check="equal temperature", system="topological",
                     condition="T_L=T_R=1, lamD=0.1", n=3,
                     value=p2v["equal_T"]["J"], se=p2v["equal_T"]["se"],
                     note="J consistent with 0"))
    lr = p2v["linear_response"]["dT0.4_10seeds"]
    rows.append(dict(check="linear response", system="topological",
                     condition="dT=0.4, 10-seed rerun", n=10,
                     value=lr["R_s"], se=lr["se"], note="R_s consistent with 0"))
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "table10_validation_checks.csv", index=False)
    md_table(df, TAB / "table10_validation_checks.md")


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
    figure5()
    figure6()
    tables()
    print("Wrote manuscript figures and tables.")
