"""Checks on the parameter files and the shipped ligand topology."""
import re
from pathlib import Path

import pytest

from mdlib import itp_charge, parse_mdp

ROOT = Path(__file__).resolve().parents[1]
MDP = ROOT / "mdp"
LIG = ROOT / "ligand"


@pytest.mark.parametrize("name", ["nvt", "npt", "md"])
def test_dynamics_mdp_common_settings(name):
    d = parse_mdp(MDP / f"{name}.mdp")
    assert d["integrator"] == "md"
    assert d["constraints"] == "h-bonds"
    assert d["coulombtype"] == "PME"
    assert d["cutoff-scheme"] == "Verlet"
    assert d["tc-grps"].split() == ["Protein_CEL", "Water_and_ions"]
    assert d["ref-t"].split() == ["300", "300"]
    assert float(d["rvdw"]) == float(d["rcoulomb"]) == 1.0


def test_nvt_has_no_pressure_coupling_and_generates_velocities():
    d = parse_mdp(MDP / "nvt.mdp")
    assert d["pcoupl"] == "no" and d["gen-vel"] == "yes"


def test_npt_and_md_use_c_rescale_and_continue():
    for name in ("npt", "md"):
        d = parse_mdp(MDP / f"{name}.mdp")
        assert d["pcoupl"] == "C-rescale" and d["continuation"] == "yes" and d["gen-vel"] == "no"


def test_production_has_no_restraints():
    assert "define" not in parse_mdp(MDP / "md.mdp")
    for name in ("nvt", "npt"):
        assert "-DPOSRES" in parse_mdp(MDP / f"{name}.mdp")["define"]


def test_timestep_matches_step_count():
    for name, ps in (("nvt", 100), ("npt", 200)):
        d = parse_mdp(MDP / f"{name}.mdp")
        assert float(d["dt"]) * int(d["nsteps"]) == pytest.approx(ps)


def test_all_stages_use_two_femtosecond_steps_without_mass_repartitioning():
    for name in ("nvt", "npt", "md"):
        d = parse_mdp(MDP / f"{name}.mdp")
        assert float(d["dt"]) == 0.002
        assert "mass-repartition-factor" not in d


def test_ligand_is_neutral_celecoxib():
    q, n = itp_charge(LIG / "CEL_mol.itp")
    assert n == 40            # C17 H14 F3 N3 O2 S
    assert q == pytest.approx(0.0, abs=1e-3)


def test_ligand_composition():
    text = (LIG / "CEL_mol.itp").read_text()
    block = re.search(r"\[ *atoms *\]\n(.*?)\n\s*\n", text, re.S).group(1)
    elements = {}
    for line in block.splitlines():
        if line.startswith(";") or not line.strip():
            continue
        name = line.split()[4]
        el = re.match(r"[A-Z][a-z]?", name).group(0)
        if el not in ("C", "H", "F", "N", "O", "S"):
            el = el[0]
        elements[el] = elements.get(el, 0) + 1
    assert elements == {"C": 17, "H": 14, "F": 3, "N": 3, "O": 2, "S": 1}


def test_ligand_restraints_cover_heavy_atoms_only():
    rows = [l for l in (LIG / "posre_CEL.itp").read_text().splitlines()
            if l.strip() and not l.startswith(("[", ";"))]
    assert len(rows) == 26
