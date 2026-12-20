"""Phase IV normalization audit: global RMS, boundary-local RMS, edge-mode
projected interaction, and anharmonic energy matching.

Does NOT overwrite original Phase IV files.
Outputs:
  data/raw/phase4_norm_audit_raw.csv
  data/processed/phase4_norm_audit.json
"""
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from controls.trivial_boundary import primary_control  # noqa: E402
from models.bisl import bisl_masses  # noqa: E402
from models.dynamical_matrix import dynamical_matrix, eigenmodes  # noqa: E402
from transport.rectification import rectification  # noqa: E402

N = 20
T_H, T_C = 1.5, 0.5
T_REF = 1.0
LAM, LAM_D = 0.01, 0.1
DT = 0.025
WORKERS = 8

RAW_OUT = ROOT / "data" / "raw" / "phase4_norm_audit_raw.csv"
PROC_OUT = ROOT / "data" / "processed" / "phase4_norm_audit.json"


@njit(cache=True, fastmath=False)
def run_traj_bond(x0, v0, masses, Tbath, lam, springs, lamD, beta_val, dt,
                  n_equil, block_len, n_blocks, seed, pinning):
    np.random.seed(seed)
    N = masses.size
    x = x0.copy()
    v = v0.copy()
    invm = 1.0 / masses
    c1 = np.ones(N)
    c2 = np.zeros(N)
    for i in range(N):
        if lam[i] > 0.0:
            g = lam[i] * invm[i]
            c1[i] = np.exp(-g * dt)
            c2[i] = np.sqrt((Tbath[i] * invm[i]) * (1.0 - c1[i] * c1[i]))

    F = np.zeros(N)
    for i in range(N):
        F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
    for n in range(N - 1):
        r = x[n + 1] - x[n]
        f = springs[n] * r + beta_val * r * r * r
        F[n] += f
        F[n + 1] -= f

    for _ in range(n_equil):
        for i in range(N):
            v[i] += 0.5 * dt * F[i] * invm[i]
            x[i] += 0.5 * dt * v[i]
        for i in range(N):
            if lam[i] > 0.0:
                v[i] = c1[i] * v[i] + c2[i] * np.random.normal(0.0, 1.0)
        for i in range(N):
            x[i] += 0.5 * dt * v[i]
        for i in range(N):
            F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
        for n in range(N - 1):
            r = x[n + 1] - x[n]
            f = springs[n] * r + beta_val * r * r * r
            F[n] += f
            F[n + 1] -= f
        for i in range(N):
            v[i] += 0.5 * dt * F[i] * invm[i]

    block_J = np.zeros(n_blocks)
    for blk in range(n_blocks):
        sJ = 0.0
        for _ in range(block_len):
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]
                x[i] += 0.5 * dt * v[i]
            for i in range(N):
                if lam[i] > 0.0:
                    v[i] = c1[i] * v[i] + c2[i] * np.random.normal(0.0, 1.0)
            for i in range(N):
                x[i] += 0.5 * dt * v[i]
            for i in range(N):
                F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                f = springs[n] * r + beta_val * r * r * r
                F[n] += f
                F[n + 1] -= f
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]
            jtot = 0.0
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                Vp = springs[n] * r + beta_val * r * r * r
                jtot += -0.5 * (v[n] + v[n + 1]) * Vp
            sJ += jtot / (N - 1)
        block_J[blk] = sJ / block_len
    return block_J.mean()


def compute_normalizations(masses, springs, pinning, lamD=LAM_D, T_ref=T_REF):
    """Compute beta matched under 4 criteria for a given chain."""
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    K = np.sqrt(masses)[:, None] * D * np.sqrt(masses)[None, :]
    C = T_ref * np.linalg.pinv(K, hermitian=True)
    x_var = np.diag(C)
    r_var = x_var[:-1] + x_var[1:] - 2.0 * np.diag(C, 1)

    # 1. Global RMS force matching: 4*lamD*sqrt(mean(15*x_var^3)) == beta*sqrt(mean(15*r_var^3))
    rms_on_global = 4.0 * lamD * float(np.sqrt(15.0 * np.mean(x_var ** 3)))
    beta_global = rms_on_global / float(np.sqrt(15.0 * np.mean(r_var ** 3)))

    # 2. Boundary-local RMS force matching at site 0 / bond 0
    rms_on_b0 = 4.0 * lamD * float(np.sqrt(15.0 * x_var[0] ** 3))
    beta_boundary = rms_on_b0 / float(np.sqrt(15.0 * r_var[0] ** 3))

    # 3. Edge-mode-projected quartic self-interaction matching:
    #    U_on = lamD * sum X_i^4 * Q^4  vs  U_bond = (beta/4) * sum (X_{n+1}-X_n)^4 * Q^4
    w2, _, X = eigenmodes(masses, springs=springs, pinning=pinning)
    j_edge = int(np.argmin(np.abs(w2 - 2.5)))
    psi = X[:, j_edge]
    psi = psi / np.linalg.norm(psi)
    coeff_on = lamD * float(np.sum(psi ** 4))
    coeff_bond = 0.25 * float(np.sum(np.diff(psi) ** 4))
    beta_edge = coeff_on / coeff_bond

    # 4. Total anharmonic energy matching at T_ref:
    #    <U_on> = 3 * lamD * sum x_var^2  vs  <U_bond> = (3/4) * beta * sum r_var^2
    U_on = 3.0 * lamD * float(np.sum(x_var ** 2))
    beta_energy = U_on / (0.75 * float(np.sum(r_var ** 2)))

    return dict(
        beta_global=float(beta_global),
        beta_boundary=float(beta_boundary),
        beta_edge=float(beta_edge),
        beta_energy=float(beta_energy),
        rms_on_global=rms_on_global,
        rms_on_boundary0=rms_on_b0,
        rms_bond_boundary0_at_global=float(beta_global * np.sqrt(15.0 * r_var[0] ** 3)),
        edge_omega2=float(w2[j_edge]),
        edge_coeff_on=coeff_on,
        edge_coeff_bond_unit=coeff_bond,
        U_on_total=U_on,
        U_bond_total_unit=float(0.75 * np.sum(r_var ** 2)),
    )


def _worker(task):
    sname, label, lamD_val, beta_val, direction, seed_idx, t_equil, t_prod = task
    if sname == "topo":
        masses = bisl_masses(N, 0.5, 2.0)
        springs = np.ones(N - 1)
        pinning = np.zeros(N)
    else:
        masses, springs, pinning = primary_control(k1=0.75)
    TL, TR = (T_H, T_C) if direction == "fwd" else (T_C, T_H)
    Tbath = np.zeros(N)
    lamv = np.zeros(N)
    Tbath[0], Tbath[-1] = TL, TR
    lamv[0], lamv[-1] = LAM, LAM

    rng = np.random.default_rng(555000 + seed_idx)
    x0 = np.zeros(N)
    v0 = rng.normal(0.0, np.sqrt(0.5 * (T_H + T_C) / masses))

    n_equil = int(round(t_equil / DT))
    n_prod = int(round(t_prod / DT))
    n_blocks = 80
    block_len = n_prod // n_blocks
    rng_seed = 666000 + hash((sname, label)) % 100000 + (0 if direction == "fwd" else 500) + seed_idx
    if rng_seed < 0:
        rng_seed = -rng_seed

    J_avg = run_traj_bond(
        x0, v0, masses, Tbath, lamv, springs, lamD_val, beta_val, DT,
        n_equil, block_len, n_blocks, int(rng_seed % (2**31 - 1)), pinning
    )
    return dict(system=sname, norm=label, lamD=lamD_val, beta=beta_val,
                direction=direction, seed_idx=seed_idx, J_avg=float(J_avg))


def main():
    t0 = time.time()
    m_p, s_p, p_p = primary_control(k1=0.75)
    norms = {
        "topo": compute_normalizations(bisl_masses(N, 0.5, 2.0), np.ones(N - 1), np.zeros(N)),
        "primary": compute_normalizations(m_p, s_p, p_p),
    }
    print("=== PHASE IV NORMALIZATION TABLE ===")
    for s, n in norms.items():
        print(f"  {s:7s}: beta_global={n['beta_global']:.4f}, beta_boundary={n['beta_boundary']:.4f}, "
              f"beta_edge={n['beta_edge']:.4f}, beta_energy={n['beta_energy']:.4f}")

    # Run NEMD comparing onsite vs all 4 bond normalizations for topo & primary
    # (16 seeds/dir, t_equil=2e5, t_prod=4e5 at dt=0.025 -> ~140s on 8 workers)
    # Note: for primary, beta_boundary=0.14 (very small!), beta_edge & beta_energy are O(1-2).
    t_equil = 200_000.0
    t_prod = 400_000.0
    n_seeds = 16
    tasks = []
    for s in ("topo", "primary"):
        n = norms[s]
        configs = [
            ("onsite", LAM_D, 0.0),
            ("bond_global", 0.0, n["beta_global"]),
            ("bond_boundary", 0.0, n["beta_boundary"]),
            ("bond_edge", 0.0, n["beta_edge"]),
            ("bond_energy", 0.0, n["beta_energy"]),
        ]
        for label, ld, bv in configs:
            for d in ("fwd", "rev"):
                for k in range(n_seeds):
                    tasks.append((s, label, ld, bv, d, k, t_equil, t_prod))

    print(f"Running {len(tasks)} Phase IV normalization-audit trajectories...", flush=True)
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        rows = list(ex.map(_worker, tasks))
    elapsed = time.time() - t0
    print(f"Done in {elapsed:.1f}s", flush=True)

    RAW_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    summary = {"meta": dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                            n_seeds=n_seeds, t_equil=t_equil, t_prod=t_prod,
                            elapsed_s=elapsed),
               "normalizations": norms,
               "results": {}}
    print("\n=== PHASE IV NORMALIZATION AUDIT RESULTS (dt=0.025, n=16/dir) ===")
    for s in ("topo", "primary"):
        summary["results"][s] = {}
        for label in ("onsite", "bond_global", "bond_boundary", "bond_edge", "bond_energy"):
            sf = [r["J_avg"] for r in rows if r["system"] == s and r["norm"] == label and r["direction"] == "fwd"]
            sr = [r["J_avg"] for r in rows if r["system"] == s and r["norm"] == label and r["direction"] == "rev"]
            jf, sef = float(np.mean(sf)), float(np.std(sf, ddof=1) / np.sqrt(len(sf)))
            jr, ser = float(np.mean(sr)), float(np.std(sr, ddof=1) / np.sqrt(len(sr)))
            rect = rectification(jf, jr, sef, ser, dT=T_H - T_C)
            summary["results"][s][label] = dict(se_F=sef, se_R=ser, **rect)
            print(f"  {s:7s} {label:14s}: J_F={jf:+.4e} J_R={jr:+.4e} "
                  f"R_s={rect['R_s']:+.4f}±{rect['se_R_s']:.4f} G_avg={rect['G_avg']:.3e}")

    PROC_OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
