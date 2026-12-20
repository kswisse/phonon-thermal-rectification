"""Validate the Langevin integrator fluctuation-dissipation normalization.

A harmonic chain connected to two equal-temperature baths must equilibrate to that
temperature at every mass (T_i = m_i <v_i^2> = T) with zero net current.
"""
import numpy as np

from dynamics.nemd import run_nemd


def test_equilibrium_temperature():
    r = run_nemd(6, 0.5, 2.0, T_L=1.0, T_R=1.0, lam=0.2, lamD=0.0,
                 dt=0.02, n_equil=400_000, block_len=50_000, n_blocks=60, seed=3)
    T = r["T_local"]
    assert np.all(np.abs(T - 1.0) < 0.15), T
    assert abs(T.mean() - 1.0) < 0.06, T.mean()
    assert abs(r["J_avg"]) < 1e-2, r["J_avg"]


def test_quartic_chain_equilibrium():
    # on-site quartic does not break FDT: kinetic temperature still ~T
    r = run_nemd(4, 0.5, 2.0, T_L=1.0, T_R=1.0, lam=0.2, lamD=0.3,
                 dt=0.02, n_equil=400_000, block_len=50_000, n_blocks=60, seed=4)
    assert np.all(np.abs(r["T_local"] - 1.0) < 0.2), r["T_local"]


def test_springs_array_matches_uniform_k():
    from models.bisl import bisl_masses
    from models.dynamical_matrix import eigenmodes
    m = bisl_masses(8, 0.5, 2.0)
    w_k, _, _ = eigenmodes(m, k=1.3)
    w_s, _, _ = eigenmodes(m, springs=np.full(7, 1.3))
    assert np.allclose(w_k, w_s, atol=1e-12)


def test_springs_and_pinning_equilibrium():
    springs = np.ones(5)
    springs[0] = 0.4
    springs[2] = 1.8
    pin = np.zeros(6)
    pin[0], pin[1], pin[5] = 0.7, 1.2, 1.0
    r = run_nemd(6, 2.0, 0.5, T_L=1.0, T_R=1.0, lam=0.2, lamD=0.0, dt=0.02,
                 n_equil=400_000, block_len=50_000, n_blocks=60, seed=5,
                 pinning=pin, springs=springs)
    T = r["T_local"]
    assert np.all(np.abs(T - 1.0) < 0.2), T
    assert abs(T.mean() - 1.0) < 0.07, T.mean()


def test_bond_anharmonic_equilibrium():
    # cubic + quartic bond anharmonicity still satisfies FDT: kinetic T_i -> T
    alpha = np.full(5, 0.2)
    beta = np.full(5, 1.0)
    r = run_nemd(6, 0.5, 2.0, T_L=1.0, T_R=1.0, lam=0.2, lamD=0.0, dt=0.02,
                 n_equil=400_000, block_len=50_000, n_blocks=60, seed=4,
                 alpha=alpha, beta=beta)
    T = r["T_local"]
    assert np.all(np.abs(T - 1.0) < 0.2), T
    assert abs(T.mean() - 1.0) < 0.06, T.mean()
    assert abs(r["J_avg"]) < 5e-3, r["J_avg"]


def test_bond_anharmonic_changes_current():
    # strong bond quartic must change the nonequilibrium current vs harmonic chain
    common = dict(N=6, m1=0.5, m2=2.0, T_L=1.2, T_R=0.8, lam=0.1, lamD=0.0,
                  dt=0.02, n_equil=100_000, block_len=20_000, n_blocks=30)
    r0 = run_nemd(seed=1, **common)
    r1 = run_nemd(seed=1, alpha=np.zeros(5), beta=np.full(5, 3.0), **common)
    assert np.isfinite(r1["J_avg"])
    assert abs(r1["J_avg"] - r0["J_avg"]) > 1e-5
