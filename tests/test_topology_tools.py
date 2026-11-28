from pathlib import Path

import pytest

import topology_tools as tt

ITP = """; header
[ atomtypes ]
; name
 c3  c3  12.01  0.0  A  0.34  0.45
[ moleculetype ]
CEL 3
[ atoms ]
; nr type resi res atom cgnr charge mass
1 c3 1 CEL C1 1 0.0 12.01
2 hc 1 CEL H1 2 0.0 1.008

[ bonds ]
1 2 1
"""

TOP = """#include "amber99sb-ildn.ff/forcefield.itp"

[ moleculetype ]
Protein_chain_A 3

; Include water topology
#include "amber99sb-ildn.ff/tip3p.itp"

[ system ]
x

[ molecules ]
; Compound        #mols
Protein_chain_A     1
"""


def test_split_itp():
    a, m = tt.split_itp(ITP)
    assert a.startswith("[ atomtypes ]") and "moleculetype" not in a
    assert m.startswith("[ moleculetype ]")


def test_split_itp_requires_atomtypes_first():
    with pytest.raises(ValueError):
        tt.split_itp("[ moleculetype ]\nx\n[ atomtypes ]\n")


def test_add_ligand_orders_includes_and_molecules(tmp_path):
    top = tmp_path / "topol.top"
    itp = tmp_path / "CEL.itp"
    top.write_text(TOP)
    itp.write_text(ITP)
    tt.add_ligand(top, itp)
    text = top.read_text()
    assert text.index("forcefield.itp") < text.index("CEL_atomtypes.itp") < text.index("[ moleculetype ]")
    assert text.index("CEL_mol.itp") < text.index("tip3p.itp")
    mols = [l.split()[0] for l in text.split("[ molecules ]")[1].splitlines() if l.strip() and not l.startswith(";")]
    assert mols == ["Protein_chain_A", "CEL"]
    assert (tmp_path / "CEL_mol.itp").exists() and (tmp_path / "CEL_atomtypes.itp").exists()


def test_ligand_posres_selects_heavy_atoms(tmp_path):
    itp = tmp_path / "m.itp"
    itp.write_text(tt.split_itp(ITP)[1])
    out = tmp_path / "posre.itp"
    assert tt.ligand_posres(itp, out) == 1
    assert out.read_text().splitlines()[2].split()[0] == "1"


def test_add_posres_is_idempotent(tmp_path):
    top = tmp_path / "topol.top"
    top.write_text('#include "CEL_mol.itp"\n')
    pos = tmp_path / "posre_CEL.itp"
    tt.add_posres(top, pos)
    once = top.read_text()
    tt.add_posres(top, pos)
    assert top.read_text() == once and "#ifdef POSRES_LIG" in once


def test_merge_gro_renumbers(tmp_path):
    a, b, o = (tmp_path / n for n in ("a.gro", "b.gro", "o.gro"))
    a.write_text("t\n    1\n    1ALA      N    1   0.100   0.200   0.300\n   1.0 1.0 1.0\n")
    b.write_text("t\n    1\n    1CEL     C1    1   0.400   0.500   0.600\n   1.0 1.0 1.0\n")
    tt.merge_gro(a, b, o)
    lines = o.read_text().splitlines()
    assert lines[1].strip() == "2" and lines[3][15:20].strip() == "2" and "CEL" in lines[3]
