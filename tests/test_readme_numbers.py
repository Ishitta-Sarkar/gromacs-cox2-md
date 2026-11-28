"""The numbers quoted in README.md must match the files in results/."""
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"
README = (ROOT / "README.md").read_text()


def load(name):
    return json.loads((R / name).read_text())


def test_system_numbers_in_readme():
    s = load("system_summary.json")
    assert f"{s['total_atoms']:,}" in README
    assert f"{s['molecules']['SOL']:,}" in README
    assert f"{s['minimisation']['steps_to_converge']:,} steps" in README
    assert f"{s['minimisation']['max_force_kJ_mol_nm']:.0f} kJ" in README
    box = s["box_vectors_after_npt_nm"]
    assert f"{box[0]:.3f} × {box[1]:.3f} × {box[2]:.3f} nm" in README


def test_structure_numbers_in_readme():
    a = load("analysis_summary.json")
    for v in (a["backbone_rmsd_A"]["mean"], a["backbone_rmsd_A"]["max"], a["ligand_rmsd_protein_frame_A"]["mean"],
              a["ligand_rmsd_vs_crystal_A"]["max"], a["rg_protein_A"]["mean"], a["rmsf_calpha_A"]["max"],
              a["hbonds_mean_per_frame"]):
        assert f"{v:.2f}" in README
    assert f"{a['production_ns']} ns" in README


def test_energy_numbers_in_readme():
    e = load("production_energies.json")
    assert f"{e['conserved_drift_per_ns_kJmol']:.0f} kJ" in README
    assert f"{e['Temperature']['mean']:.2f}" in README
    d = load("discarded_4fs_hmr_run/summary.json")
    assert f"{abs(d['conserved_energy_drift_per_ns_kJ_mol']):,.0f}" in README
    assert str(d["lincs_warnings"]) in README
    assert f"{d['temperature_sd_K']:.1f}" in README


def test_files_named_in_readme_exist():
    import re
    names = set(re.findall(r"`((?:results|figures|scripts|mdp|inputs|ligand|tests)/[A-Za-z0-9_./-]+\.[A-Za-z0-9]+)`", README))
    names |= set(re.findall(r"\]\(((?:figures|results)/[^)]+)\)", README))
    assert names
    missing = [n for n in sorted(names) if not (ROOT / n).exists()]
    assert not missing, missing
