"""Phase III tests: trivial-bulk boundary-resonance control vs topological edge mode."""
import numpy as np

from controls.trivial_boundary import (
    boundary_pinnings, control_masses, left_resonance,
    mismatch_metrics, optimize_control, topological_reference,
)
from dynamics.nemd import run_nemd
from models.ssh import couplings_from_masses
from topology.winding_number import analytic_winding


def test_control_bulk_is_trivial():
    t1, t2 = couplings_from_masses(2.0, 0.5)
    assert analytic_winding(t1, t2) == 0


def test_control_matches_edge_frequency_and_counts():
    topo = topological_reference()
    opt = optimize_control()
    ctrl = left_resonance(control_masses(), opt["pinning"])
    assert topo["n_in_gap"] == 1 and ctrl["n_in_gap"] == 1
    assert ctrl["side"] == "left"
    assert abs(ctrl["omega2"] - topo["omega2"]) < 1e-9
    mm = mismatch_metrics(topo, ctrl)
    assert mm["rel_delta_ipr"] < 0.01
    assert mm["delta_contact_weight"] < 0.005
    assert mm["delta_edge_weight"] < 0.005
    assert mm["profile_l1"] < 0.15     # internal profile mismatch is quantified, nonzero


def test_right_pinning_removes_trivial_zero_mode():
    masses = control_masses()
    pin_noR = boundary_pinnings(1.5, kappa_right=None)
    pin_R = boundary_pinnings(1.5, kappa_right=1.0)
    # without the right pinning the intrinsic right zero mode sits at 2.5 as well
    c_noR = left_resonance(masses, pin_noR)
    assert c_noR["n_in_gap"] >= 2
    c_R = left_resonance(masses, pin_R)
    assert c_R["n_in_gap"] == 1


def test_family_exact_mode_and_c1_identity():
    from controls.trivial_boundary import U_STAR, family_arrays, c1_matched_m2
    from controls.mode_matching import chain_diagnostics, primary_mode
    import numpy as np
    u = U_STAR
    x = [u, 1.0]
    for k in range(1, 9):
        amp = 0.25 ** k
        x += [amp, -amp]
    x = np.asarray(x)
    p = x ** 2 / np.sum(x ** 2)
    p1_expected, ipr_expected = float(p[0]), float(np.sum(p ** 2))
    for m1p, m2p, k1 in [(0.5, c1_matched_m2(0.5), 0.75), (0.4, 1.0, 1.0),
                         (2.0, 0.5, 1.0), (0.7816, 2.0, 1.0)]:
        m, springs, pin = family_arrays(m1p, m2p, k1)
        d = chain_diagnostics(m, springs=springs, pinning=pin)
        mo = primary_mode(d)
        assert d["n_in_gap"] == 1 and mo["side"] == "left"
        assert abs(mo["omega2"] - 2.5) < 1e-10
        assert abs(mo["p1"] - p1_expected) < 1e-9
        assert abs(mo["ipr"] - ipr_expected) < 1e-6
        C1 = m1p * u * u / (m1p * u * u + m2p + 1.0 / 6.0)
        assert abs(mo["C1"] - C1) < 1e-9
        assert abs(sum(d["ldos"].values()) - 1.0) < 1e-9


def test_primary_control_mismatches():
    from controls.trivial_boundary import primary_control
    from controls.mode_matching import chain_diagnostics, compare_to_topo
    from models.bisl import bisl_masses
    topo = chain_diagnostics(bisl_masses(20, 0.5, 2.0), gap_masses=(0.5, 2.0))
    m, springs, pin = primary_control()
    ctrl = chain_diagnostics(m, springs=springs, pinning=pin)
    mm = compare_to_topo(topo, ctrl)
    assert abs(mm["delta_omega2"]) < 1e-10
    assert abs(mm["rel_delta_ipr"]) < 0.01
    assert abs(mm["delta_p1"]) < 0.003
    assert abs(mm["delta_C1"]) < 1e-6
    assert abs(mm["delta_ew4"]) < 0.01
    assert mm["profile_l1"] < 0.15
    # unavoidable structural mismatch: the trivial contact has no acoustic weight
    assert mm["acoustic_weight_delta"] < -0.1
    assert mm["n_extra_localized"] == 0


def test_integrator_with_pinning_equilibrates():
    pin = np.zeros(6)
    pin[0] = 5.0
    pin[5] = 1.0
    r = run_nemd(6, 2.0, 0.5, T_L=1.0, T_R=1.0, lam=0.2, lamD=0.0,
                 dt=0.02, n_equil=400_000, block_len=50_000, n_blocks=60,
                 seed=7, pinning=pin)
    T = r["T_local"]
    assert np.all(np.abs(T - 1.0) < 0.2), T
    assert abs(T.mean() - 1.0) < 0.07, T.mean()
