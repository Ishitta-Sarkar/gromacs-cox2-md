"""Consistency checks on the tables written by scripts/04_analyse.py and shipped in results/."""
import json
from pathlib import Path

import pandas as pd
import pytest

R = Path(__file__).resolve().parents[1] / "results"
pytestmark = pytest.mark.skipif(not (R / "analysis_summary.json").exists(), reason="no results yet")


@pytest.fixture(scope="module")
def summary():
    return json.loads((R / "analysis_summary.json").read_text())


def test_time_series_matches_summary(summary):
    ts = pd.read_csv(R / "timeseries_structure.csv")
    assert len(ts) == summary["frames"]
    assert ts.time_ps.is_monotonic_increasing
    assert ts.time_ps.iloc[0] == 0
    assert ts.time_ps.iloc[-1] / 1000 == pytest.approx(summary["production_ns"])
    assert (ts.drop(columns="time_ps") >= 0).all().all()


def test_rmsd_starts_at_zero_and_stays_finite():
    ts = pd.read_csv(R / "timeseries_structure.csv")
    assert ts.rmsd_backbone_A.iloc[0] == pytest.approx(0.0, abs=1e-3)
    assert ts.rmsd_backbone_A.max() < 20


def test_rmsf_covers_all_residues():
    rmsf = pd.read_csv(R / "rmsf_calpha.csv")
    assert len(rmsf) == 552
    assert rmsf.resid.min() == 18 and rmsf.resid.max() == 569
    assert (rmsf.rmsf_calpha_A > 0).all()


def test_hbond_occupancies_are_fractions():
    occ = pd.read_csv(R / "hbond_occupancy.csv")
    if len(occ):
        assert occ.occupancy.between(0, 1).all()
        assert (occ.mean_dist_A <= 3.5).all() and (occ.mean_angle_deg >= 150).all()


def test_hbond_series_length_matches_frames(summary):
    hb = pd.read_csv(R / "timeseries_hbonds.csv")
    assert len(hb) == summary["frames"]


def test_contact_occupancies_are_fractions():
    c = pd.read_csv(R / "ligand_contacts.csv")
    assert c.contact_occupancy.between(0, 1).all()
    assert c.in_crystal_contact_shell.any()


def test_ligand_stays_in_contact_with_protein(summary):
    assert summary["min_ligand_protein_distance_A"]["max"] < 5.0


def test_thermostat_and_barostat_targets():
    e = json.loads((R / "production_energies.json").read_text())
    assert e["Temperature"]["mean"] == pytest.approx(300, abs=2)
    assert 980 < e["Density"]["mean"] < 1060
    assert e["Pressure"]["mean"] == pytest.approx(1, abs=15)


def test_system_summary_is_consistent():
    s = json.loads((R / "system_summary.json").read_text())
    m = s["molecules"]
    # 8856 protein atoms, 40 ligand atoms, 3 atoms per water, 1 per ion
    assert s["total_atoms"] == 8856 + 40 + 3 * m["SOL"] + m["NA"] + m["CL"]
    assert m["NA"] - m["CL"] == -s["protein_total_charge_e"]      # neutral system
    assert s["minimisation"]["max_force_kJ_mol_nm"] < s["minimisation"]["force_tolerance_kJ_mol_nm"]
    assert sum(s["histidine_states"].values()) == 17
    assert s["disulfide_bonds"] == 5
    eq = s["equilibration_second_half_means"]
    assert eq["nvt_temperature_second_half_mean"] == pytest.approx(300, abs=2)
    assert eq["npt_temperature_second_half_mean"] == pytest.approx(300, abs=2)
    assert 1000 < eq["npt_density_second_half_mean"] < 1060


def test_hbond_counting_matches_gromacs_legacy_tool():
    c = json.loads((R / "hbond_crosscheck.json").read_text())
    assert c["frames_mine"] == c["frames_gmx"]
    assert c["mean_mine"] == pytest.approx(c["mean_gmx"])
    assert c["max_abs_difference"] == 0


def test_production_energy_is_conserved(summary):
    e = json.loads((R / "production_energies.json").read_text())
    # the conserved quantity should not drift by more than a few hundred kJ/mol per ns
    assert abs(e["conserved_drift_per_ns_kJmol"]) < 2000


def test_discarded_run_is_documented():
    d = R / "discarded_4fs_hmr_run"
    assert (d / "energies.csv").exists() and (d / "md_4fs_hmr.mdp").exists()
    assert "mass-repartition-factor" in (d / "md_4fs_hmr.mdp").read_text()
