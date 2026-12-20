"""Tests for the bond-anharmonicity equilibrium-force normalization."""
import numpy as np


def test_covariance_and_matched_force_levels():
    from anharm.normalization import harmonic_covariance, matched_bond_coefficients
    x_var, r_var = harmonic_covariance(20)
    assert np.all(x_var > 0) and np.all(r_var > 0)
    # free-end unit-spring chain: relative stretch variance is T/k = 1
    assert np.allclose(r_var, 1.0, atol=1e-9)
    c = matched_bond_coefficients()
    assert c["beta"] > 0 and c["alpha"] > 0
    assert c["single_well"]
    assert abs(c["rms_bond_quartic"] - c["rms_on_quartic"]) < 1e-10
    assert 0.1 < c["rms_bond_cubic"] / c["rms_on_quartic"] < 1.0
    # matched beta scales linearly with lamD
    c2 = matched_bond_coefficients(lamD=0.2)
    assert abs(c2["beta"] / c["beta"] - 2.0) < 1e-12


def test_bond_arrays_broadcast():
    from anharm.normalization import bond_arrays
    a, b = bond_arrays(5, beta=2.0, alpha=[0.1, 0.2, 0.3, 0.4])
    assert b.shape == (4,) and np.allclose(b, 2.0)
    assert np.allclose(a, [0.1, 0.2, 0.3, 0.4])
