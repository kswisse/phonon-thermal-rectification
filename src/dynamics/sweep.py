"""Generic process-parallel NEMD task sweep (safe on Windows spawn)."""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from dynamics.nemd import run_nemd


def run_task(task):
    """Run one NEMD trajectory described by a plain dict (picklable)."""
    kw = dict(task["kw"])
    r = run_nemd(
        task["N"], task.get("m1", 0.5), task.get("m2", 2.0),
        task["T_L"], task["T_R"], task["lam"], task["lamD"],
        seed=task["seed"], masses=task.get("masses"), pinning=task.get("pinning"),
        springs=task.get("springs"), alpha=task.get("alpha"), beta=task.get("beta"),
        **kw,
    )
    out = dict(J_avg=float(r["J_avg"]), J_se=float(r["J_se"]),
               J_bath_L=float(r["J_bath_L"]), J_bath_R=float(r["J_bath_R"]),
               block_J=[float(v) for v in r["block_J"]],
               T_local=[float(v) for v in r["T_local"]],
               J_profile=[float(v) for v in r["J_profile"]])
    for key in ("tag", "condition", "system", "direction", "seed", "realization",
                "sigma", "disorder_class"):
        if key in task:
            out[key] = task[key]
    return out


def run_tasks(tasks, workers=8):
    """Map run_task over tasks in parallel, preserving order."""
    if not tasks:
        return []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(run_task, tasks, chunksize=1))


def aggregate(Js):
    """Mean and standard error of independent per-trajectory currents."""
    a = np.asarray(Js, dtype=float)
    se = float(a.std(ddof=1) / np.sqrt(a.size)) if a.size > 1 else float("nan")
    return float(a.mean()), se
