#!/usr/bin/env python3
"""Prepare protein and ligand inputs for the COX-2/celecoxib simulation.

Protein: chain A of PDB 3LN1 (murine COX-2), protein atoms only, first
alternate location. Heme, glycans, detergent, waters and the crystallographic
ligand are removed.

Ligand: the top-ranked AutoDock Vina pose of celecoxib from the redocking
study (inputs/celecoxib_vina_pose1_heavy_atoms.sdf, 0.509 A heavy-atom RMSD to
the crystal pose). Bond orders are assigned from the SMILES template and
hydrogens are added with RDKit; the heavy-atom coordinates are kept.

Usage: python scripts/00_prepare_inputs.py [workdir]
"""
import sys
import urllib.request
from pathlib import Path

import gemmi
from rdkit import Chem
from rdkit.Chem import AllChem

PDB_ID = "3LN1"
CHAIN = "A"
CELECOXIB_SMILES = "Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F"
ROOT = Path(__file__).resolve().parents[1]


def fetch_pdb(dest: Path) -> Path:
    if not dest.exists():
        url = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
        with urllib.request.urlopen(url, timeout=60) as r:
            dest.write_bytes(r.read())
    return dest


def extract_protein(pdb_path: Path, out_path: Path) -> dict:
    """Write chain A protein atoms (first altloc) and return a short report."""
    st = gemmi.read_structure(str(pdb_path))
    st.setup_entities()
    ch = st[0][CHAIN]
    new = gemmi.Structure()
    new.cell = st.cell
    new.spacegroup_hm = st.spacegroup_hm
    model = gemmi.Model("1")
    chain = gemmi.Chain(CHAIN)
    n_res = 0
    numbers = []
    for res in ch:
        if res.het_flag == "H":
            continue
        r2 = gemmi.Residue()
        r2.name, r2.seqid = res.name, res.seqid
        for atom in res:
            if atom.altloc not in ("\0", "A"):
                continue
            a = gemmi.Atom()
            a.name, a.element, a.pos = atom.name, atom.element, atom.pos
            a.occ, a.b_iso, a.altloc = 1.0, atom.b_iso, "\0"
            r2.add_atom(a)
        chain.add_residue(r2)
        n_res += 1
        numbers.append(res.seqid.num)
    model.add_chain(chain)
    new.add_model(model)
    new.write_pdb(str(out_path))
    gaps = [(a, b) for a, b in zip(numbers, numbers[1:]) if b != a + 1]
    return {"residues": n_res, "first": numbers[0], "last": numbers[-1], "gaps": gaps}


def build_ligand(sdf_in: Path, sdf_out: Path) -> dict:
    """Bond orders from SMILES, add hydrogens, keep the docked heavy atoms."""
    pose = Chem.SDMolSupplier(str(sdf_in), removeHs=False, sanitize=False)[0]
    template = Chem.MolFromSmiles(CELECOXIB_SMILES)
    pose = AllChem.AssignBondOrdersFromTemplate(template, Chem.RemoveHs(pose, sanitize=False))
    Chem.SanitizeMol(pose)
    heavy = pose.GetConformer().GetPositions()
    molh = Chem.AddHs(pose, addCoords=True)
    # Relax only the new hydrogens; heavy atoms stay at the docked positions.
    props = AllChem.MMFFGetMoleculeProperties(molh)
    ff = AllChem.MMFFGetMoleculeForceField(molh, props)
    for i in range(molh.GetNumAtoms()):
        if molh.GetAtomWithIdx(i).GetAtomicNum() > 1:
            ff.AddFixedPoint(i)
    ff.Minimize(maxIts=2000)
    molh.SetProp("_Name", "CEL")
    w = Chem.SDWriter(str(sdf_out))
    w.write(molh)
    w.close()
    shift = abs(molh.GetConformer().GetPositions()[: len(heavy)] - heavy).max()
    return {"atoms": molh.GetNumAtoms(), "heavy": len(heavy), "max_heavy_shift_A": float(shift)}


def main():
    work = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "work"
    work.mkdir(parents=True, exist_ok=True)
    pdb = fetch_pdb(work / f"{PDB_ID}.pdb")
    rep = extract_protein(pdb, work / "protein_chainA.pdb")
    print("protein:", rep)
    assert not rep["gaps"], "chain has internal gaps"
    print("ligand:", build_ligand(ROOT / "inputs" / "celecoxib_vina_pose1_heavy_atoms.sdf", work / "celecoxib_H.sdf"))


if __name__ == "__main__":
    main()
