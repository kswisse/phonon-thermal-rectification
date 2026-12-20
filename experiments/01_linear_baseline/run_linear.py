"""Phase I experiment: BISL/SSH reconstruction, band structure, edge modes, winding.

Run from the project root:  python experiments/01_linear_baseline/run_linear.py
Writes data to data/processed/ and figures to figures/.
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from models.bisl import bisl_masses          # noqa: E402
from models.dynamical_matrix import eigenmodes  # noqa: E402
from models.ssh import couplings_from_masses, ssh_from_bisl  # noqa: E402
from topology.edge_modes import find_edge_modes  # noqa: E402
from topology.winding_number import winding_number, analytic_winding  # noqa: E402

PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"
PROC.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def diatomic_dispersion(k, t1, t2):
    """Physical BISL dispersion (NN spacing a=1): w^2 = s -/+ sqrt(s^2 - 4 t1 t2 sin^2(k/2))."""
    s = t1 + t2
    disc = np.clip(s * s - 4.0 * t1 * t2 * np.sin(k / 2.0) ** 2, 0.0, None)
    return np.sqrt(s - np.sqrt(disc)), np.sqrt(s + np.sqrt(disc))


def main():
    summary = {}
    configs = {
        "N20_topo": (20, 0.5, 2.0),
        "N20_triv": (20, 2.0, 0.5),
        "N21_topo": (21, 0.5, 2.0),
        "N21_triv": (21, 2.0, 0.5),
    }
    eigen_rows = []
    for tag, (N, m1, m2) in configs.items():
        m = bisl_masses(N, m1, m2)
        w2, U, X = eigenmodes(m)
        t1, t2 = couplings_from_masses(m1, m2)
        modes, gap = find_edge_modes(m)
        nu = winding_number(t1, t2)
        summary[tag] = dict(N=N, m1=m1, m2=m2, t1=t1, t2=t2,
                            nu=nu, nu_analytic=analytic_winding(t1, t2),
                            gap=gap, n_edge=len(modes), edge_modes=modes,
                            omega2=[float(x) for x in w2])
        for j in range(N):
            eigen_rows.append(dict(config=tag, mode=j, omega2=float(w2[j]),
                                   omega=float(np.sqrt(max(w2[j], 0.0)))))

    (PROC / "phase1_summary.json").write_text(json.dumps(summary, indent=2))
    with open(PROC / "phase1_eigenfrequencies.csv", "w", encoding="utf-8") as f:
        f.write("config,mode,omega2,omega\n")
        for r in eigen_rows:
            f.write(f"{r['config']},{r['mode']},{r['omega2']:.10f},{r['omega']:.10f}\n")

    # ---- Figure 1: dispersion with gap + finite-chain modes ----
    m = bisl_masses(20, 0.5, 2.0)
    t1, t2 = couplings_from_masses(0.5, 2.0)
    k = np.linspace(-np.pi, np.pi, 801)
    lo, hi = diatomic_dispersion(k, t1, t2)
    w2, U, X = eigenmodes(m)
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(k, lo, color="C0", lw=1.5, label="acoustic")
    ax.plot(k, hi, color="C0", lw=1.5, label="optical")
    ax.axhspan(2 * min(t1, t2), 2 * max(t1, t2), color="0.85", alpha=0.6,
               label=f"bulk gap ({2*min(t1,t2):.1f}–{2*max(t1,t2):.1f} in $\\omega^2$)")
    # finite-chain eigenfrequencies vs mode index mapped to k via zone folding is not
    # meaningful; instead plot them as horizontal ticks at k=0 column for reference.
    for j, wj2 in enumerate(w2):
        ax.plot(0.0, np.sqrt(max(wj2, 0.0)), "k.", ms=4)
    modes, gap = find_edge_modes(m)
    for mo in modes:
        ax.plot(0.0, mo["omega"], "r*", ms=14, zorder=5, label="edge mode")
    ax.set_xlabel("k (unit cell)")
    ax.set_ylabel(r"$\omega$")
    ax.set_title("BISL dispersion (N=20, $m_1$=0.5, $m_2$=2, topological)")
    ax.set_xlim(-np.pi, np.pi)
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_band_structure.png", dpi=160)
    plt.close(fig)

    # ---- Figure 2: edge-state localization, topological vs trivial ----
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, (tag, (N, m1, m2)) in zip(axes, [("N20_topo", (20, 0.5, 2.0)),
                                             ("N20_triv", (20, 2.0, 0.5))]):
        m = bisl_masses(N, m1, m2)
        w2, U, X = eigenmodes(m)
        modes, gap = find_edge_modes(m)
        mo = modes[0]
        psi = X[:, mo["index"]]
        psi = psi / np.max(np.abs(psi))
        ax.bar(np.arange(N), np.abs(psi) ** 2, color="C3" if "topo" in tag else "C2")
        nu = analytic_winding(*couplings_from_masses(m1, m2))
        ax.set_title(f"{tag}: $\\nu$={nu}, edge on {mo['side']}, IPR={mo['ipr']:.2f}")
        ax.set_xlabel("site index")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel(r"$|\psi_n|^2$ (normalised)")
    fig.suptitle("Edge-state localization: topological (left edge) vs trivial (right edge)")
    fig.tight_layout()
    fig.savefig(FIG / "fig2_edge_localization.png", dpi=160)
    plt.close(fig)

    # ---- Figure 3: winding number, q(k) trajectory ----
    fig, ax = plt.subplots(figsize=(4.6, 4.6))
    for (t1x, t2x, col, lab) in [(0.5, 2.0, "C3", r"$t_2>t_1$: $\nu=1$"),
                                 (2.0, 0.5, "C2", r"$t_1>t_2$: $\nu=0$")]:
        q = t1x + t2x * np.exp(-1j * k)
        ax.plot(q.real, q.imag, color=col, label=lab)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.plot(0, 0, "k+", ms=12)
    ax.set_aspect("equal")
    ax.set_xlabel(r"Re $q(k)$")
    ax.set_ylabel(r"Im $q(k)$")
    ax.set_title("Winding of $q(k)=t_1+t_2e^{-ika}$ (origin marked +)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_winding.png", dpi=160)
    plt.close(fig)

    # print a compact summary
    for tag in configs:
        s = summary[tag]
        print(f"{tag}: N={s['N']} nu={s['nu']:+.3f} (analytic {s['nu_analytic']}) "
              f"#edge={s['n_edge']} gap=({s['gap']['lo']:.2f},{s['gap']['hi']:.2f})")
        for mo in s["edge_modes"]:
            print(f"    omega={mo['omega']:.5f} IPR={mo['ipr']:.3f} "
                  f"xi={mo['xi_left'] if mo['side']=='left' else mo['xi_right']:.2f} "
                  f"side={mo['side']}")
    print("wrote:", PROC / "phase1_summary.json", "and", FIG / "fig1..3")


if __name__ == "__main__":
    main()
