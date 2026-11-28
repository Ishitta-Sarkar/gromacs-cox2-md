"""Run grompp on the shipped .mdp files with celecoxib in a small water box.

This checks that the parameter files, the ligand topology and the force-field
selection are mutually consistent. It needs GROMACS and is skipped otherwise.
"""
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
GMX = shutil.which("gmx")
pytestmark = pytest.mark.skipif(GMX is None, reason="GROMACS (gmx) not installed")

TOP = """#include "amber99sb-ildn.ff/forcefield.itp"
#include "CEL_atomtypes.itp"
#include "CEL_mol.itp"
#ifdef POSRES_LIG
#include "posre_CEL.itp"
#endif
; there is no protein in this test system, so POSRES is only referenced
#ifdef POSRES
#endif
#include "amber99sb-ildn.ff/tip3p.itp"
#include "amber99sb-ildn.ff/ions.itp"

[ system ]
celecoxib in water

[ molecules ]
CEL 1
"""


def run(args, cwd, stdin=None):
    return subprocess.run([GMX, *args], cwd=cwd, input=stdin, text=True, capture_output=True)


@pytest.fixture(scope="module")
def small_system(tmp_path_factory):
    d = tmp_path_factory.mktemp("lig")
    for f in (ROOT / "ligand").glob("*"):
        shutil.copy(f, d / f.name)
    (d / "topol.top").write_text(TOP)
    assert run(["editconf", "-f", "CEL.gro", "-o", "box.gro", "-bt", "cubic", "-d", "1.2", "-c"], d).returncode == 0
    r = run(["solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-o", "solv.gro", "-p", "topol.top"], d)
    assert r.returncode == 0, r.stderr
    # Index groups named as in the .mdp files: the ligand stands in for Protein_CEL.
    n = int((d / "solv.gro").read_text().splitlines()[1])
    ligand = list(range(1, 41))
    water = list(range(41, n + 1))
    def block(name, atoms):
        rows = [" ".join(f"{i:5d}" for i in atoms[k:k + 15]) for k in range(0, len(atoms), 15)]
        return f"[ {name} ]\n" + "\n".join(rows) + "\n"
    (d / "index.ndx").write_text(block("System", ligand + water) + block("Protein_CEL", ligand)
                                 + block("Water_and_ions", water))
    return d


@pytest.mark.parametrize("name", ["em", "nvt", "npt", "md"])
def test_grompp_accepts_mdp(small_system, name):
    d = small_system
    cmd = ["grompp", "-f", str(ROOT / "mdp" / f"{name}.mdp"), "-c", "solv.gro", "-p", "topol.top",
           "-n", "index.ndx", "-o", f"{name}.tpr", "-r", "solv.gro"]
    r = run(cmd, d)
    assert r.returncode == 0, r.stderr[-1500:]


def test_ligand_in_water_minimises(small_system):
    d = small_system
    r = run(["grompp", "-f", str(ROOT / "mdp" / "em.mdp"), "-c", "solv.gro", "-p", "topol.top",
             "-n", "index.ndx", "-o", "em_test.tpr"], d)
    assert r.returncode == 0, r.stderr[-1500:]
    r = run(["mdrun", "-deffnm", "em_test", "-nsteps", "200", "-ntmpi", "1", "-ntomp", "2"], d)
    assert r.returncode == 0, r.stderr[-1500:]
    assert (d / "em_test.gro").exists()
