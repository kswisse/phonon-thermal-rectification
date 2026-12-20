"""Phase VI validation: timestep refinement (0.05, 0.025, 0.0125, 0.00625) with
exact discrete BAOAB thermostat work (J_O_L, J_O_R), continuous bath proxy
(J_bath_L, J_bath_R), and coupled initial conditions.

Does NOT modify src/ or overwrite any original data files.
Outputs:
  data/raw/phase6_dt_validation_raw.csv
  data/processed/phase6_dt_validation.json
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
from transport.rectification import rectification  # noqa: E402

N = 20
T_H, T_C = 1.5, 0.5
LAM, LAM_D = 0.01, 0.1
WORKERS = 8

RAW_OUT = ROOT / "data" / "raw" / "phase6_dt_validation_raw.csv"
PROC_OUT = ROOT / "data" / "processed" / "phase6_dt_validation.json"


@njit(cache=True, fastmath=False)
def _total_energy(x, v, masses, springs, pinning, lamD):
    E = 0.0
    N = masses.size
    for i in range(N):
        E += 0.5 * masses[i] * v[i] * v[i] + lamD * x[i] * x[i] * x[i] * x[i] \
            + 0.5 * pinning[i] * x[i] * x[i]
    for n in range(N - 1):
        r = x[n + 1] - x[n]
        E += 0.5 * springs[n] * r * r
    return E


@njit(cache=True, fastmath=False)
def run_traj_exact_work(x0, v0, masses, Tbath, lam, springs, lamD, dt,
                        n_equil, block_len, n_blocks, seed, pinning):
    """BAOAB (fastmath=False) tracking exact discrete OU thermostat work."""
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
        f = springs[n] * r
        F[n] += f
        F[n + 1] -= f

    # equilibration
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
            f = springs[n] * r
            F[n] += f
            F[n + 1] -= f
        for i in range(N):
            v[i] += 0.5 * dt * F[i] * invm[i]

    E_start = _total_energy(x, v, masses, springs, pinning, lamD)

    sum_J = np.zeros(N - 1)
    block_J = np.zeros(n_blocks)
    sum_v2L = 0.0
    sum_v2R = 0.0
    work_L = 0.0
    work_R = 0.0

    for blk in range(n_blocks):
        sJ = 0.0
        for _ in range(block_len):
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]
                x[i] += 0.5 * dt * v[i]
            # O-step: record exact discrete energy injected by each bath
            vL_b = v[0]
            vL_a = c1[0] * vL_b + c2[0] * np.random.normal(0.0, 1.0)
            v[0] = vL_a
            work_L += 0.5 * masses[0] * (vL_a * vL_a - vL_b * vL_b)

            vR_b = v[N - 1]
            vR_a = c1[N - 1] * vR_b + c2[N - 1] * np.random.normal(0.0, 1.0)
            v[N - 1] = vR_a
            work_R += 0.5 * masses[N - 1] * (vR_a * vR_a - vR_b * vR_b)

            for i in range(N):
                x[i] += 0.5 * dt * v[i]
            for i in range(N):
                F[i] = -4.0 * lamD * x[i] * x[i] * x[i] - pinning[i] * x[i]
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                f = springs[n] * r
                F[n] += f
                F[n + 1] -= f
            for i in range(N):
                v[i] += 0.5 * dt * F[i] * invm[i]

            jtot = 0.0
            for n in range(N - 1):
                r = x[n + 1] - x[n]
                Vp = springs[n] * r
                jb = -0.5 * (v[n] + v[n + 1]) * Vp
                sum_J[n] += jb
                jtot += jb
            sJ += jtot / (N - 1)
            sum_v2L += v[0] * v[0]
            sum_v2R += v[N - 1] * v[N - 1]
        block_J[blk] = sJ / block_len

    E_end = _total_energy(x, v, masses, springs, pinning, lamD)
    n_prod = block_len * n_blocks
    t_prod = n_prod * dt
    J_avg = block_J.mean()
    J_O_L = work_L / t_prod            # power INTO chain from left bath
    J_O_R = -work_R / t_prod           # power OUT OF chain into right bath
    J_bath_L = lam[0] * (Tbath[0] / masses[0] - sum_v2L / n_prod)
    J_bath_R = -lam[N - 1] * (Tbath[N - 1] / masses[N - 1] - sum_v2R / n_prod)
    dE_per_t = (E_end - E_start) / t_prod
    return J_avg, J_O_L, J_O_R, J_bath_L, J_bath_R, dE_per_t, sum_J / n_prod


def _worker(task):
    sname, direction, dt, seed, t_equil, t_prod = task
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

    # Same initial (x0, v0) paired across all timesteps for a given (sname, direction, seed_idx)
    rng = np.random.default_rng(777000 + seed)
    x0 = np.zeros(N)
    v0 = rng.normal(0.0, np.sqrt(0.5 * (T_H + T_C) / masses))

    n_equil = int(round(t_equil / dt))
    n_prod = int(round(t_prod / dt))
    n_blocks = 100
    block_len = n_prod // n_blocks
    # Unique Langevin RNG seed per dt to avoid identical stream correlation bias
    rng_seed = 900000 + int(round(1.0 / dt)) * 1000 + seed + (0 if direction == "fwd" else 500)

    J_avg, J_O_L, J_O_R, J_bL, J_bR, dE_t, prof = run_traj_exact_work(
        x0, v0, masses, Tbath, lamv, springs, LAM_D, dt,
        n_equil, block_len, n_blocks, rng_seed, pinning
    )
    return dict(
        system=sname, direction=direction, dt=dt, seed_idx=seed,
        J_avg=float(J_avg), J_O_L=float(J_O_L), J_O_R=float(J_O_R),
        J_bath_L=float(J_bL), J_bath_R=float(J_bR),
        dE_per_t=float(dE_t),
        interior_std_rel=float(prof[1:-1].std() / abs(prof[1:-1].mean())),
    )


def main():
    t0 = time.time()
    dts = [0.05, 0.025, 0.0125, 0.00625]
    # Physical times: t_equil=3e5 (>6000 bath relaxation times), t_prod=3e5
    # With 8 seeds per (system, dir, dt), total 128 trajectories.
    t_equil = 300_000.0
    t_prod = 300_000.0
    n_seeds = 8

    tasks = []
    for dt in dts:
        for sname in ("topo", "primary"):
            for direction in ("fwd", "rev"):
                for k in range(n_seeds):
                    tasks.append((sname, direction, dt, k, t_equil, t_prod))

    print(f"Running {len(tasks)} Phase VI dt-refinement trajectories on {WORKERS} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        rows = list(ex.map(_worker, tasks))
    elapsed = time.time() - t0
    print(f"Done in {elapsed:.1f}s", flush=True)

    RAW_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    summary = {"meta": dict(dts=dts, n_seeds=n_seeds, t_equil=t_equil, t_prod=t_prod,
                            N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, elapsed_s=elapsed,
                            fastmath=False),
               "by_dt": {}}

    for dt in dts:
        dkey = f"{dt:.5g}"
        summary["by_dt"][dkey] = {}
        for sname in ("topo", "primary"):
            entry = {}
            for direction in ("fwd", "rev"):
                sub = [r for r in rows if r["dt"] == dt and r["system"] == sname and r["direction"] == direction]
                J = np.array([r["J_avg"] for r in sub])
                JOL = np.array([r["J_O_L"] for r in sub])
                JOR = np.array([r["J_O_R"] for r in sub])
                JbL = np.array([r["J_bath_L"] for r in sub])
                JbR = np.array([r["J_bath_R"] for r in sub])
                dE = np.array([r["dE_per_t"] for r in sub])
                istd = np.array([r["interior_std_rel"] for r in sub])
                # exact discrete balance: J_O_L - J_O_R - dE/dt = 0 (up to integrator energy drift!)
                res_O = (JOL - JOR) - dE
                entry[direction] = dict(
                    J=float(J.mean()), se=float(J.std(ddof=1) / np.sqrt(len(J))),
                    J_O_L=float(JOL.mean()), J_O_R=float(JOR.mean()),
                    J_bath_L=float(JbL.mean()), J_bath_R=float(JbR.mean()),
                    dE_per_t=float(dE.mean()),
                    exact_work_residual=float(res_O.mean()),
                    exact_work_residual_se=float(res_O.std(ddof=1) / np.sqrt(len(res_O))),
                    rel_exact_res_pct=float(100.0 * res_O.mean() / abs(J.mean())),
                    rel_bath_L_pct=float(100.0 * (JbL.mean() - J.mean()) / J.mean()),
                    rel_bath_R_pct=float(100.0 * (JbR.mean() - J.mean()) / J.mean()),
                    interior_std_rel_mean=float(istd.mean()),
                )
            rect = rectification(entry["fwd"]["J"], entry["rev"]["J"],
                                 entry["fwd"]["se"], entry["rev"]["se"], dT=T_H - T_C)
            entry.update(rect)
            summary["by_dt"][dkey][sname] = entry
            print(f"dt={dkey:7s} {sname:7s} | J_F={entry['fwd']['J']:+.5e}±{entry['fwd']['se']:.1e} "
                  f"J_R={entry['rev']['J']:+.5e}±{entry['rev']['se']:.1e} "
                  f"R_s={rect['R_s']:+.4f}±{rect['se_R_s']:.4f} "
                  f"res_O={entry['fwd']['rel_exact_res_pct']:+.2f}%/{entry['rev']['rel_exact_res_pct']:+.2f}%",
                  flush=True)

    PROC_OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved {RAW_OUT.name} and {PROC_OUT.name}", flush=True)


if __name__ == "__main__":
    main()
