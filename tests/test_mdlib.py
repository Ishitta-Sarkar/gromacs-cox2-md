import numpy as np
import pytest

from mdlib import (block_average, hbond_geometry, itp_charge, kabsch_rmsd, occupancy,
                   parse_mdp, parse_xvg, radius_of_gyration)


def random_rotation(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


def test_kabsch_rmsd_invariant_to_rigid_motion():
    rng = np.random.default_rng(1)
    p = rng.normal(size=(30, 3))
    q = p @ random_rotation(rng).T + np.array([5.0, -2.0, 7.0])
    assert kabsch_rmsd(p, q) == pytest.approx(0.0, abs=1e-9)
    assert kabsch_rmsd(p, q, fit=False) > 1.0


def test_kabsch_rmsd_known_displacement():
    p = np.zeros((4, 3))
    q = p + np.array([3.0, 4.0, 0.0])
    assert kabsch_rmsd(p, q, fit=False) == pytest.approx(5.0)


def test_kabsch_rejects_shape_mismatch():
    with pytest.raises(ValueError):
        kabsch_rmsd(np.zeros((3, 3)), np.zeros((4, 3)))


def test_radius_of_gyration_two_equal_masses():
    pos = np.array([[0.0, 0, 0], [2.0, 0, 0]])
    assert radius_of_gyration(pos, [1.0, 1.0]) == pytest.approx(1.0)


def test_radius_of_gyration_mass_weighting():
    pos = np.array([[0.0, 0, 0], [3.0, 0, 0]])
    # masses 3:1 put the centre of mass at x = 0.75
    expected = np.sqrt((3 * 0.75**2 + 1 * 2.25**2) / 4)
    assert radius_of_gyration(pos, [3.0, 1.0]) == pytest.approx(expected)


def test_hbond_geometry_linear_bond_accepted():
    ok, dist, ang = hbond_geometry([0, 0, 0], [1.0, 0, 0], [2.9, 0, 0])
    assert ok and dist == pytest.approx(2.9) and ang == pytest.approx(180.0)


def test_hbond_geometry_rejects_long_distance_and_bent_angle():
    assert not hbond_geometry([0, 0, 0], [1.0, 0, 0], [3.6, 0, 0])[0]
    ok, _, ang = hbond_geometry([0, 0, 0], [1.0, 0, 0], [1.0, 2.5, 0])
    assert not ok and ang == pytest.approx(90.0)


def test_occupancy():
    assert occupancy([True, False, True, True]) == 0.75
    assert occupancy([]) == 0.0


def test_block_average_constant_series_has_zero_error():
    m, e = block_average(np.full(100, 2.5), 5)
    assert m == pytest.approx(2.5) and e == pytest.approx(0.0)


def test_block_average_short_series():
    with pytest.raises(ValueError):
        block_average([1.0, 2.0], 5)


def test_parse_xvg(tmp_path):
    f = tmp_path / "t.xvg"
    f.write_text('# comment\n@ title "Temperature"\n@ xaxis  label "Time (ps)"\n'
                 '@ yaxis  label "(K)"\n@ s0 legend "Temperature"\n0 300.0\n2 301.5\n')
    data, meta = parse_xvg(f)
    assert data.shape == (2, 2) and data[1, 1] == 301.5
    assert meta["title"] == "Temperature" and meta["legend"] == ["Temperature"]


def test_parse_mdp_normalises_keys(tmp_path):
    f = tmp_path / "a.mdp"
    f.write_text("; c\nref_t = 300 300 ; K\nTau-T = 0.1 0.1\n")
    d = parse_mdp(f)
    assert d["ref-t"] == "300 300" and d["tau-t"] == "0.1 0.1"


def test_itp_charge(tmp_path):
    f = tmp_path / "x.itp"
    f.write_text("[ atoms ]\n; nr type\n1 c3 1 CEL C1 1 0.25 12.01\n2 c3 1 CEL C2 2 -0.25 12.01\n\n[ bonds ]\n")
    q, n = itp_charge(f)
    assert q == pytest.approx(0.0) and n == 2
