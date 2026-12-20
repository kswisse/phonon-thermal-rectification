"""NEMD driver: build the BISL, run forward/reverse biases, extract currents + temperatures."""
import numpy as np
from models.bisl import bisl_masses
from dynamics.integrators import run_trajectory


def make_bath(N, T_L, T_R, lam):
    Tbath = np.zeros(N)
    lamv = np.zeros(N)
    Tbath[0] = T_L
    Tbath[N - 1] = T_R
    lamv[0] = lam
    lamv[N - 1] = lam
    return Tbath, lamv


def run_nemd(N, m1, m2, T_L, T_R, lam, lamD, dt=0.05,
             n_equil=1_000_000, block_len=20_000, n_blocks=40,
             seed=0, x0=None, v0=None, k=1.0, pinning=None, masses=None, springs=None,
             alpha=None, beta=None):
    """Run one NEMD trajectory. Returns observables dict.

    Temperatures: T_i = m_i <v_i^2> (kB=1).  Bond current: J_{n+1/2} = -1/2<(v_n+v_{n+1}) V'_n(r_n)>.
    Bath power (independent current estimate): J_bath,i = lam_i (T_i/m_i - <v_i^2>).
    pinning: optional length-N array of on-site harmonic pinning constants (0 = none).
    masses: optional length-N mass array; when given it overrides the alternating (m1, m2).
    springs: optional length-(N-1) array of bond spring constants; when given it overrides k.
    alpha, beta: optional length-(N-1) arrays of cubic / quartic bond coefficients.
    """
    if masses is None:
        masses = bisl_masses(N, m1, m2)
    else:
        masses = np.asarray(masses, dtype=np.float64)
        if masses.size != N:
            raise ValueError("masses must have length N")
    Tbath, lamv = make_bath(N, T_L, T_R, lam)
    if pinning is None:
        pinning = np.zeros(N)
    pinning = np.asarray(pinning, dtype=np.float64)
    if springs is None:
        springs = np.full(N - 1, float(k))
    else:
        springs = np.asarray(springs, dtype=np.float64)
        if springs.size != N - 1:
            raise ValueError("springs must have length N-1")
    if alpha is None:
        alpha = np.zeros(N - 1)
    else:
        alpha = np.asarray(alpha, dtype=np.float64)
        if alpha.size != N - 1:
            raise ValueError("alpha must have length N-1")
    if beta is None:
        beta = np.zeros(N - 1)
    else:
        beta = np.asarray(beta, dtype=np.float64)
        if beta.size != N - 1:
            raise ValueError("beta must have length N-1")
    if x0 is None:
        x0 = np.zeros(N)
    if v0 is None:
        # initialise velocities at the mean temperature: equilibrium initial condition
        rng = np.random.default_rng(12345 + int(seed))
        v0 = rng.normal(0.0, np.sqrt(0.5 * (T_L + T_R) / masses))
    mean_v2, mean_J, block_J, block_v2L, block_v2R, mean_x2 = run_trajectory(
        x0.astype(np.float64), v0.astype(np.float64), masses.astype(np.float64),
        Tbath.astype(np.float64), lamv.astype(np.float64), springs.astype(np.float64),
        lamD, dt, int(n_equil), int(block_len), int(n_blocks), int(seed), pinning,
        alpha, beta)

    T_local = masses * mean_v2
    J_avg = float(np.mean(block_J))
    J_se = float(np.std(block_J, ddof=1) / np.sqrt(len(block_J))) if len(block_J) > 1 else 0.0
    # independent current estimates from each reservoir
    J_bath_L = lam * (Tbath[0] / masses[0] - block_v2L.mean())
    J_bath_R = -lam * (Tbath[-1] / masses[-1] - block_v2R.mean())
    return dict(
        N=N, m1=m1, m2=m2, T_L=T_L, T_R=T_R, lam=lam, lamD=lamD,
        masses=masses, springs=springs, T_local=T_local, J_profile=mean_J,
        J_avg=J_avg, J_se=J_se,
        J_bath_L=float(J_bath_L), J_bath_R=float(J_bath_R),
        block_J=block_J, mean_v2=mean_v2,
    )


def run_forward_reverse(N, m1, m2, T_H, T_C, lam, lamD, **kw):
    """Forward: hot on left. Reverse: hot on right. Returns dict with both."""
    fwd = run_nemd(N, m1, m2, T_H, T_C, lam, lamD, **kw)
    rev = run_nemd(N, m1, m2, T_C, T_H, lam, lamD, **kw)
    return fwd, rev


def run_condition(N, m1, m2, T_L, T_R, lam, lamD, n_seeds=4, seed_base=0, **kw):
    """Run several independent trajectories and aggregate the current.

    The honest error bar is the standard error of the per-seed means (independent
    realisations). Returns dict with J, se, per-seed values and a representative
    temperature profile / current profile from the first seed.
    """
    Js = []
    reps = []
    for s in range(n_seeds):
        r = run_nemd(N, m1, m2, T_L, T_R, lam, lamD, seed=seed_base + s, **kw)
        Js.append(r["J_avg"])
        reps.append(r)
    Js = np.asarray(Js)
    mean = float(Js.mean())
    if n_seeds > 1:
        se = float(Js.std(ddof=1) / np.sqrt(n_seeds))
    else:
        se = float(reps[0]["J_se"])
    return dict(J=mean, se=se, Js=Js, n_seeds=n_seeds,
                T_local=reps[0]["T_local"], J_profile=reps[0]["J_profile"],
                reps=reps)


def _nemd_worker(task):
    N, m1, m2, T_L, T_R, lam, lamD, seed, kw, masses, pinning, springs = task
    return run_nemd(N, m1, m2, T_L, T_R, lam, lamD, seed=seed, masses=masses,
                    pinning=pinning, springs=springs, **kw)


def run_condition_parallel(N, m1, m2, T_L, T_R, lam, lamD, n_seeds=4, seed_base=0,
                           workers=None, **kw):
    """Process-parallel version of run_condition (same statistics/subset convention).

    masses/pinning/springs may be passed as kwargs. Returns the run_condition dict
    plus seed-averaged T_local and J_profile.
    """
    from concurrent.futures import ProcessPoolExecutor
    masses = kw.pop("masses", None)
    pinning = kw.pop("pinning", None)
    springs = kw.pop("springs", None)
    tasks = [(N, m1, m2, T_L, T_R, lam, lamD, seed_base + s, kw, masses, pinning, springs)
             for s in range(n_seeds)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        reps = list(ex.map(_nemd_worker, tasks))
    Js = np.asarray([r["J_avg"] for r in reps])
    mean = float(Js.mean())
    se = float(Js.std(ddof=1) / np.sqrt(n_seeds)) if n_seeds > 1 else float(reps[0]["J_se"])
    return dict(J=mean, se=se, Js=Js, n_seeds=n_seeds,
                T_local=np.mean([r["T_local"] for r in reps], axis=0),
                J_profile=np.mean([r["J_profile"] for r in reps], axis=0),
                J_bath_L=float(np.mean([r["J_bath_L"] for r in reps])),
                J_bath_R=float(np.mean([r["J_bath_R"] for r in reps])),
                reps=reps)
