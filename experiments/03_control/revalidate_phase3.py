"""Phase III revalidation at validated dt=0.025 (fastmath=False, exact OU work).

Reruns paired topological vs primary trivial control (32 seeds/direction,
t_equil=3e5, t_prod=6e5, dt=0.025), performs a complete mode-matching and
boundary nonlinear-force audit (including BOTH left and right bath contacts),
and computes 10,000-resample bootstrap CIs for R_s and Delta R.

Does NOT overwrite any original Phase III data.
Outputs:
  data/raw/phase3_revalidation_raw.csv
  data/processed/phase3_revalidation.json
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
sys.path.insert(0, str(ROOT / "experiments" / "06_validation"))

from controls.mode_matching import chain_diagnostics, primary_mode  # noqa: E402
from controls.trivial_boundary import (TRIVIAL_M1, TRIVIAL_M2, family_arrays,  # noqa: E402
                                       primary_control)
from models.bisl import bisl_masses  # noqa: E402
from models.dynamical_matrix import dynamical_matrix, eigenmodes  # noqa: E402
from transport.rectification import rectification  # noqa: E402
from validate_phase6_dt import run_traj_exact_work  # noqa: E402

N = 20
T_H, T_C = 1.5, 0.5
LAM, LAM_D = 0.01, 0.1
DT = 0.025
WORKERS = 8

RAW_OUT = ROOT / "data" / "raw" / "phase3_revalidation_raw.csv"
PROC_OUT = ROOT / "data" / "processed" / "phase3_revalidation.json"


def _audit_system(name, masses, springs, pinning, gap_masses, T_ref=1.0):
    diag = chain_diagnostics(masses, springs=springs, pinning=pinning,
                             gap_masses=gap_masses)
    pm = primary_mode(diag)
    w2, _, X = eigenmodes(masses, springs=springs, pinning=pinning)
    ldosN = masses[-1] * X[-1, :] ** 2
    lo, hi = diag["gap"]["lo"], diag["gap"]["hi"]
    # Harmonic covariance for boundary nonlinear-force distribution
    D = dynamical_matrix(masses, springs=springs, pinning=pinning)
    K = np.sqrt(masses)[:, None] * D * np.sqrt(masses)[None, :]
    C = T_ref * np.linalg.pinv(K, hermitian=True)
    x_var = np.diag(C)
    rms_on = 4.0 * LAM_D * np.sqrt(15.0) * (x_var ** 1.5)
    return dict(
        name=name,
        n_in_gap=diag["n_in_gap"],
        omega=pm["omega"] if pm else None,
        omega2=pm["omega2"] if pm else None,
        ipr=pm["ipr"] if pm else None,
        xi=pm["xi"] if pm else None,
        edge_weight_4=pm["ew4"] if pm else None,
        p1=pm["p1"] if pm else None,
        C1=pm["C1"] if pm else None,
        side=pm["side"] if pm else None,
        ldos_left=diag["ldos"],
        ldos_right=dict(
            acoustic=float(ldosN[w2 <= lo].sum()),
            gap=float(ldosN[(w2 > lo) & (w2 < hi)].sum()),
            optical=float(ldosN[w2 >= hi].sum()),
        ),
        mass_left=float(masses[0]),
        mass_right=float(masses[-1]),
        pinning_left_2=[float(pinning[0]), float(pinning[1])],
        pinning_right=float(pinning[-1]),
        x_var_left_4=[float(v) for v in x_var[:4]],
        x_var_right=float(x_var[-1]),
        rms_onsite_left_4=[float(v) for v in rms_on[:4]],
        rms_onsite_right=float(rms_on[-1]),
        rms_onsite_mean=float(rms_on.mean()),
    )


def _worker(task):
    sname, direction, seed_idx, t_equil, t_prod = task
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

    # Paired initial conditions across topo and primary for identical seed_idx
    rng = np.random.default_rng(333000 + seed_idx)
    x0 = np.zeros(N)
    v0 = rng.normal(0.0, np.sqrt(0.5 * (T_H + T_C) / masses))

    n_equil = int(round(t_equil / DT))
    n_prod = int(round(t_prod / DT))
    n_blocks = 120
    block_len = n_prod // n_blocks
    rng_seed = 400000 + (0 if sname == "topo" else 2000) + (0 if direction == "fwd" else 500) + seed_idx

    J_avg, J_O_L, J_O_R, J_bL, J_bR, dE_t, prof = run_traj_exact_work(
        x0, v0, masses, Tbath, lamv, springs, LAM_D, DT,
        n_equil, block_len, n_blocks, rng_seed, pinning
    )
    return dict(
        system=sname, direction=direction, dt=DT, seed_idx=seed_idx,
        J_avg=float(J_avg), J_O_L=float(J_O_L), J_O_R=float(J_O_R),
        J_bath_L=float(J_bL), J_bath_R=float(J_bR),
        dE_per_t=float(dE_t),
        interior_std_rel=float(prof[1:-1].std() / abs(prof[1:-1].mean())),
    )


def main():
    t0 = time.time()
    # 1. Mode-matching & boundary nonlinear-force audit
    m_p, s_p, p_p = primary_control(k1=0.75)
    m_triv, s_triv, p_triv = bisl_masses(N, TRIVIAL_M1, TRIVIAL_M2), np.ones(N - 1), np.zeros(N)
    m_pure, s_pure, p_pure = family_arrays(TRIVIAL_M1, 0.5, 1.0)
    audit = {
        "topo": _audit_system("topo", bisl_masses(N, 0.5, 2.0), np.ones(N - 1),
                              np.zeros(N), (0.5, 2.0)),
        "primary": _audit_system("primary", m_p, s_p, p_p, (TRIVIAL_M1, TRIVIAL_M2)),
        "triv_mirror": _audit_system("triv_mirror", m_triv, s_triv, p_triv, (TRIVIAL_M1, TRIVIAL_M2)),
        "pure_pin": _audit_system("pure_pin", m_pure, s_pure, p_pure, (TRIVIAL_M1, TRIVIAL_M2)),
    }

    # 2. Paired NEMD at validated dt = 0.025, 32 seeds/dir
    t_equil = 300_000.0
    t_prod = 600_000.0
    n_seeds = 32
    tasks = [(s, d, k, t_equil, t_prod)
             for s in ("topo", "primary")
             for d in ("fwd", "rev")
             for k in range(n_seeds)]
    print(f"Running {len(tasks)} Phase III revalidation trajectories (dt={DT})...", flush=True)
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        rows = list(ex.map(_worker, tasks))
    elapsed = time.time() - t0
    print(f"Done in {elapsed:.1f}s", flush=True)

    RAW_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RAW_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 3. Summaries + 10,000-resample bootstrap
    res_sys = {}
    arrs = {}
    for sname in ("topo", "primary"):
        entry = {}
        for d in ("fwd", "rev"):
            sub = [r for r in rows if r["system"] == sname and r["direction"] == d]
            J = np.array([r["J_avg"] for r in sub])
            JOL = np.array([r["J_O_L"] for r in sub])
            JOR = np.array([r["J_O_R"] for r in sub])
            dE = np.array([r["dE_per_t"] for r in sub])
            res_O = (JOL - JOR) - dE
            arrs[(sname, d)] = J
            entry[d] = dict(
                J=float(J.mean()), se=float(J.std(ddof=1) / np.sqrt(len(J))),
                std=float(J.std(ddof=1)),
                J_O_L=float(JOL.mean()), J_O_R=float(JOR.mean()),
                rel_exact_res_pct=float(100.0 * res_O.mean() / abs(J.mean())),
            )
        entry.update(rectification(entry["fwd"]["J"], entry["rev"]["J"],
                                   entry["fwd"]["se"], entry["rev"]["se"], dT=T_H - T_C))
        res_sys[sname] = entry

    rng = np.random.default_rng(20261220)
    n_boot = 10_000
    d_boot = np.empty(n_boot)
    r_boot = {"topo": np.empty(n_boot), "primary": np.empty(n_boot)}
    for b in range(n_boot):
        idx = rng.integers(0, n_seeds, size=n_seeds)
        rt = rectification(arrs[("topo", "fwd")][idx].mean(),
                           arrs[("topo", "rev")][idx].mean(), dT=T_H - T_C)["R_s"]
        rp = rectification(arrs[("primary", "fwd")][idx].mean(),
                           arrs[("primary", "rev")][idx].mean(), dT=T_H - T_C)["R_s"]
        r_boot["topo"][b] = rt
        r_boot["primary"][b] = rp
        d_boot[b] = rt - rp

    boot = {
        s: dict(
            R_s_point=res_sys[s]["R_s"],
            se_boot=float(r_boot[s].std(ddof=1)),
            ci95=[float(np.percentile(r_boot[s], 2.5)), float(np.percentile(r_boot[s], 97.5))],
        )
        for s in ("topo", "primary")
    }
    boot["delta_topo_minus_primary"] = dict(
        dR_point=float(res_sys["topo"]["R_s"] - res_sys["primary"]["R_s"]),
        se_boot=float(d_boot.std(ddof=1)),
        ci95=[float(np.percentile(d_boot, 2.5)), float(np.percentile(d_boot, 97.5))],
        p_less_zero=float((d_boot < 0).mean()),
    )

    out = dict(
        meta=dict(N=N, T_H=T_H, T_C=T_C, lam=LAM, lamD=LAM_D, dt=DT,
                  n_seeds=n_seeds, t_equil=t_equil, t_prod=t_prod,
                  fastmath=False, bootstrap_resamples=n_boot, elapsed_s=elapsed),
        transport=res_sys,
        bootstrap=boot,
        mode_audit=audit,
    )
    PROC_OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("\n=== PHASE III REVALIDATION (dt=0.025, n=32/dir) ===")
    for s in ("topo", "primary"):
        e = res_sys[s]
        print(f"  {s:7s}: J_F={e['fwd']['J']:+.5e}±{e['fwd']['se']:.1e} "
              f"J_R={e['rev']['J']:+.5e}±{e['rev']['se']:.1e} "
              f"R_s={e['R_s']:+.5f}±{e['se_R_s']:.5f} "
              f"CI95={np.round(boot[s]['ci95'], 5)} "
              f"res_O={e['fwd']['rel_exact_res_pct']:+.3f}%/{e['rev']['rel_exact_res_pct']:+.3f}%")
    bd = boot["delta_topo_minus_primary"]
    print(f"  Delta R (topo - primary) = {bd['dR_point']:+.5f} ± {bd['se_boot']:.5f}, "
          f"95% CI {np.round(bd['ci95'], 5)}, p(<0)={bd['p_less_zero']:.4f}")
    print("\n=== BOUNDARY AUDIT (topo vs primary) ===")
    for s in ("topo", "primary"):
        a = audit[s]
        print(f"  {s:7s}: w={a['omega']:.4f} ipr={a['ipr']:.4f} xi={a['xi']:.3f} p1={a['p1']:.4f} C1={a['C1']:.4f} "
              f"mL/mR={a['mass_left']}/{a['mass_right']} pinL={np.round(a['pinning_left_2'],3)} pinR={a['pinning_right']} "
              f"F_rms(L1,R,mean)=({a['rms_onsite_left_4'][0]:.2f}, {a['rms_onsite_right']:.2f}, {a['rms_onsite_mean']:.2f})")


if __name__ == "__main__":
    main()
