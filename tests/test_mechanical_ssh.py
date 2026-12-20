"""Tests for the uniform-mass mechanical SSH chain and symmetry-classified disorder."""
import numpy as np


def test_ordered_chain_exact_chiral_and_edge_mode():
    from models.mechanical_ssh import (C_DEFAULT, chiral_residual, edge_mode_report,
                                       mechanical_ssh)
    m, s, pin = mechanical_ssh(19)
    res, D = chiral_residual(m, s, pin)
    assert res < 1e-12
    # diagonal of K is exactly c everywhere, off-diagonal between sublattices only
    K = D
    assert np.allclose(np.diag(K), C_DEFAULT)
    rep = edge_mode_report(m, s, pin)
    assert abs(rep["omega2"] - C_DEFAULT) < 1e-10
    assert rep["side"] == "left" and rep["in_window"]
    assert rep["ipr"] > 0.8 and rep["p1"] > 0.9
    # topological phase t1 < t2 has a left edge mode; trivial t1 > t2 a right one
    m2, s2, pin2 = mechanical_ssh(19, t1=2.0, t2=0.5)
    res2, _ = chiral_residual(m2, s2, pin2)
    assert res2 < 1e-12
    rep2 = edge_mode_report(m2, s2, pin2)
    assert abs(rep2["omega2"] - C_DEFAULT) < 1e-10
    assert rep2["side"] == "right" and rep2["ipr"] > 0.8


def test_symmetry_preserving_disorder_keeps_chiral_and_zero_mode():
    from models.mechanical_ssh import (bond_disorder, chiral_residual, edge_mode_report,
                                       perturb_norm, positive_semidefinite)
    rng = np.random.default_rng(7)
    for sigma in (0.05, 0.2, 0.5):
        m, s, pin = bond_disorder(19, sigma, rng)
        res, _ = chiral_residual(m, s, pin)
        assert res < 1e-11
        assert positive_semidefinite(m, s, pin)
        rep = edge_mode_report(m, s, pin)
        # chiral zero mode pinned at omega^2 = c exactly, stays left-localized
        assert abs(rep["omega2"] - 2.5) < 1e-9
        assert rep["side"] == "left" and rep["ipr"] > 0.5
        assert perturb_norm(m, s, pin) > 0


def test_chiral_breaking_disorder_breaks_symmetry_and_shifts_mode():
    from models.mechanical_ssh import (chiral_residual, edge_mode_report,
                                       onsite_disorder, perturb_norm,
                                       positive_semidefinite)
    rng = np.random.default_rng(11)
    for sigma in (0.1, 0.3, 0.5):
        m, s, pin = onsite_disorder(19, sigma, rng)
        res, _ = chiral_residual(m, s, pin)
        assert res > 1e-6
        assert positive_semidefinite(m, s, pin)
        rep = edge_mode_report(m, s, pin)
        assert abs(rep["omega2"] - 2.5) > 1e-6
        assert perturb_norm(m, s, pin) > 0


def test_onsite_and_bond_disorder_have_matched_frobenius_norm():
    from models.mechanical_ssh import matched_disorder, perturb_norm
    rng = np.random.default_rng(3)
    for _ in range(5):
        pair = matched_disorder(19, 0.3, rng)
        m1, s1, p1 = pair["sts"]
        m2, s2, p2 = pair["onsite"]
        n1 = perturb_norm(m1, s1, p1)
        n2 = perturb_norm(m2, s2, p2)
        assert n1 > 0.1
        assert abs(n1 - pair["delta_norm"]) < 1e-9
        assert abs(n1 - n2) < 1e-9


def test_bisl_mass_disorder_breaks_chiral_symmetry():
    from models.bisl import bisl_masses
    from models.mechanical_ssh import bisl_strain_chiral_residual
    m0 = bisl_masses(20, 0.5, 2.0)
    r0, _ = bisl_strain_chiral_residual(m0)
    assert r0 < 1e-12
    rng = np.random.default_rng(9)
    m1 = m0 * (1.0 + 0.1 * rng.standard_normal(20))
    r1, _ = bisl_strain_chiral_residual(m1)
    assert r1 > 1e-3


def test_nnn_disorder_matrix_is_symmetric_and_breaks_chiral():
    from models.mechanical_ssh import chiral_residual, mechanical_ssh, nnn_disorder, nnn_matrix
    rng = np.random.default_rng(5)
    m, s, pin, eta = nnn_disorder(19, 0.2, rng)
    K = nnn_matrix(19, eta)
    assert np.allclose(K, K.T)
    assert np.linalg.norm(K) > 0
    # adding same-sublattice couplings breaks the chiral anticommutation
    from models.bisl import stiffness_matrix
    from models.dynamical_matrix import dynamical_matrix
    w2, _ = np.linalg.eigh(dynamical_matrix(np.ones(19), springs=s, pinning=pin) + K)
    assert w2.min() > -1e-9
    res0, _ = chiral_residual(m, s, pin)
    assert res0 < 1e-12
    D = dynamical_matrix(np.ones(19), springs=s, pinning=pin) + K
    gamma = np.where(np.arange(19) % 2 == 0, 1.0, -1.0)
    Dt = D - 2.5 * np.eye(19)
    assert np.abs(gamma[:, None] * Dt * gamma[None, :] + Dt).max() > 1e-3
