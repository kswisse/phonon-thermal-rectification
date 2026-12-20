"""Phase I acceptance tests: BISL<->SSH mapping, edge states, winding number."""
import numpy as np
import pytest

from models.bisl import bisl_masses, stiffness_matrix, strain_matrix
from models.dynamical_matrix import dynamical_matrix, eigenmodes
from models.ssh import (ssh_hamiltonian, couplings_from_masses, ssh_from_bisl,
                        mapped_energies)
from topology.winding_number import winding_number, analytic_winding
from topology.edge_modes import find_edge_modes, gap_window


def test_masses_alternate():
    m = bisl_masses(6, 0.5, 2.0)
    assert np.allclose(m, [0.5, 2.0, 0.5, 2.0, 0.5, 2.0])


def test_stiffness_symmetric_and_translation():
    K = stiffness_matrix(7)
    assert np.allclose(K, K.T)
    # constant displacement is the zero mode
    v = np.ones(7)
    assert np.allclose(K @ v, 0.0)


def test_ssh_from_strain_matches_direct():
    m = bisl_masses(20, 0.5, 2.0)
    t1, t2, H_ssh = ssh_from_bisl(m)
    assert np.isclose(t1, 1.0 / 2.0) and np.isclose(t2, 1.0 / 0.5)
    H_direct = ssh_hamiltonian(m.size - 1, t1, t2)
    assert np.allclose(H_ssh, H_direct)
    # zero diagonal
    assert np.allclose(np.diag(H_ssh), 0.0)


def test_ssh_hamiltonian_alternation():
    H = ssh_hamiltonian(5, 0.5, 2.0)
    hops = [H[s, s + 1] for s in range(4)]
    assert np.allclose(hops, [0.5, 2.0, 0.5, 2.0])


@pytest.mark.parametrize("N,m1,m2", [(20, 0.5, 2.0), (20, 2.0, 0.5), (21, 0.5, 2.0)])
def test_eigenvalue_mapping(N, m1, m2):
    """Nonzero w^2 of D map to SSH eigenvalues via E = t1+t2-w^2 (paper Eq. 6)."""
    m = bisl_masses(N, m1, m2)
    w2, U, X = eigenmodes(m)
    t1, t2 = couplings_from_masses(m1, m2)
    # one translation zero mode: smallest w^2 ~ 0
    assert abs(w2[0]) < 1e-10
    w2_nonzero = w2[1:]
    E_mapped = mapped_energies(w2_nonzero, t1, t2)
    E_ssh = np.linalg.eigvalsh(ssh_from_bisl(m)[2])
    assert np.allclose(np.sort(E_mapped), np.sort(E_ssh), atol=1e-10)


@pytest.mark.parametrize("N,m1,m2", [(20, 0.5, 2.0), (20, 2.0, 0.5), (21, 0.5, 2.0)])
def test_strain_spectrum_matches_dynamical(N, m1, m2):
    m = bisl_masses(N, m1, m2)
    w2, U, X = eigenmodes(m)
    ev_s = np.linalg.eigvalsh(strain_matrix(m))
    assert np.allclose(np.sort(ev_s), np.sort(-w2[1:]), atol=1e-10)


def test_edge_mode_count_and_frequency():
    # N=20, t1<t2 (topological): exactly one edge mode near w^2 = t1+t2 = 2.5
    m = bisl_masses(20, 0.5, 2.0)
    modes, gap = find_edge_modes(m)
    assert len(modes) == 1
    t1, t2 = couplings_from_masses(0.5, 2.0)
    assert np.isclose(modes[0]["omega2"], t1 + t2, atol=1e-8)
    assert modes[0]["side"] == "left"
    # strongly localized: IPR far above the delocalized bulk value (~1/N)
    assert modes[0]["ipr"] > 5.0 / 20


def test_odd_site_chain_switches_edge_side_with_mass_order():
    # N=20 -> 19 strain sites (odd): always exactly ONE edge state, at the weak-bond end.
    # m1>m2 (nu=0) -> edge state on the RIGHT (paper: "on the right if m1>m2").
    m = bisl_masses(20, 2.0, 0.5)
    modes, gap = find_edge_modes(m)
    assert len(modes) == 1
    assert modes[0]["side"] == "right"
    assert np.isclose(modes[0]["omega2"], 2.5, atol=1e-8)


def test_even_site_chain_trivial_has_no_edge_mode():
    # N=21 -> 20 strain sites (even): topological -> 2, trivial -> 0.
    m = bisl_masses(21, 2.0, 0.5)  # nu=0
    modes, gap = find_edge_modes(m)
    assert len(modes) == 0


def test_even_site_chain_topological_has_two_edge_modes():
    m = bisl_masses(21, 0.5, 2.0)
    modes, gap = find_edge_modes(m)
    assert len(modes) == 2


def test_winding_number():
    assert abs(winding_number(0.5, 2.0)) == pytest.approx(1.0, abs=1e-6)
    assert abs(winding_number(2.0, 0.5)) == pytest.approx(0.0, abs=1e-6)
    assert analytic_winding(0.5, 2.0) == 1
    assert analytic_winding(2.0, 0.5) == 0


def test_gap_window():
    lo, hi = gap_window(0.5, 2.0)  # t1=0.5,t2=2
    assert np.isclose(lo, 1.0) and np.isclose(hi, 4.0)
