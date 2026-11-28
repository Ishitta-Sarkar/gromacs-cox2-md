#!/usr/bin/env python3
"""Small helpers used by scripts/02_build_system.sh.

Commands
  add-ligand TOPOL ACPYPE_ITP   split the acpype itp into an atom-types file and
                                a molecule file and include both in the topology
  merge-gro PROTEIN LIGAND OUT  concatenate two .gro files
  ligand-posres ITP OUT         heavy-atom position restraints (1000 kJ/mol/nm^2)
  add-posres TOPOL POSRES       include the ligand restraints behind POSRES_LIG
  index-check NDX               confirm the groups used by the .mdp files exist
"""
import re
import sys
from pathlib import Path

FORCEFIELD_INCLUDE = re.compile(r'^#include\s+"[^"]*forcefield\.itp"\s*$', re.M)


def split_itp(text: str):
    """Return (atomtypes_block, molecule_block) from an acpype-style itp."""
    m = re.search(r"\[ *atomtypes *\]", text)
    n = re.search(r"\[ *moleculetype *\]", text)
    if not m or not n or m.start() > n.start():
        raise ValueError("expected [ atomtypes ] before [ moleculetype ]")
    return text[m.start():n.start()], text[n.start():]


def add_ligand(topol: Path, itp: Path) -> None:
    atomtypes, molecule = split_itp(itp.read_text())
    outdir = topol.parent
    (outdir / "CEL_atomtypes.itp").write_text("; GAFF2 atom types for celecoxib\n" + atomtypes)
    (outdir / "CEL_mol.itp").write_text(molecule)
    text = topol.read_text()
    m = FORCEFIELD_INCLUDE.search(text)
    if not m:
        raise ValueError("forcefield include not found in topology")
    text = text[:m.end()] + '\n\n; Ligand atom types\n#include "CEL_atomtypes.itp"\n' + text[m.end():]
    marker = "; Include water topology"
    if marker not in text:
        raise ValueError("water include marker not found in topology")
    text = text.replace(marker, '; Include ligand topology\n#include "CEL_mol.itp"\n\n' + marker, 1)
    text = text.rstrip("\n") + "\nCEL                 1\n"
    topol.write_text(text)
    # The molecule list must be ordered Protein, CEL, SOL, ions; solvate and
    # genion append SOL and ions afterwards, so CEL has to come first.
    lines = text.splitlines()
    idx = [i for i, l in enumerate(lines) if l.strip().startswith("[ molecules ]")][0]
    mol = [l for l in lines[idx + 1:] if l.strip() and not l.startswith(";")]
    cel = [l for l in mol if l.split()[0] == "CEL"]
    rest = [l for l in mol if l.split()[0] != "CEL"]
    new = lines[:idx + 1] + ["; Compound        #mols"] + rest[:1] + cel + rest[1:]
    topol.write_text("\n".join(new) + "\n")


def read_gro(path: Path):
    lines = path.read_text().splitlines()
    n = int(lines[1])
    return lines[0], lines[2:2 + n], lines[2 + n]


def merge_gro(a: Path, b: Path, out: Path) -> None:
    title, atoms_a, box = read_gro(a)
    _, atoms_b, _ = read_gro(b)
    atoms = atoms_a + atoms_b
    body = []
    for i, line in enumerate(atoms, start=1):
        body.append(line[:15] + f"{i % 100000:5d}" + line[20:])
    out.write_text(f"{title}\n{len(body):5d}\n" + "\n".join(body) + f"\n{box}\n")


def ligand_posres(itp: Path, out: Path, fc: float = 1000.0) -> int:
    text = itp.read_text()
    block = re.search(r"\[ *atoms *\]\n(.*?)\n\n", text, re.S).group(1)
    heavy = []
    for line in block.splitlines():
        if line.startswith(";") or not line.strip():
            continue
        f = line.split(";")[0].split()
        if float(f[7]) > 2.0:
            heavy.append(int(f[0]))
    rows = "".join(f"{i:6d}     1  {fc:7.0f}  {fc:7.0f}  {fc:7.0f}\n" for i in heavy)
    out.write_text("[ position_restraints ]\n; atom  type      fx      fy      fz\n" + rows)
    return len(heavy)


def add_posres(topol: Path, posres: Path) -> None:
    text = topol.read_text()
    inc = f'#include "CEL_mol.itp"\n'
    block = f'#ifdef POSRES_LIG\n#include "{posres.name}"\n#endif\n'
    if block in text:
        return
    text = text.replace(inc, inc + block, 1)
    topol.write_text(text)


def index_check(ndx: Path) -> None:
    names = re.findall(r"\[ *([^\]]+?) *\]", ndx.read_text())
    for need in ("Protein_CEL", "Water_and_ions"):
        if need not in names:
            raise SystemExit(f"index group {need} missing; found {names}")
    print("index groups ok:", ", ".join(names))


def main(argv):
    cmd = argv[1]
    p = [Path(x) for x in argv[2:]]
    if cmd == "add-ligand":
        add_ligand(*p)
    elif cmd == "merge-gro":
        merge_gro(*p)
    elif cmd == "ligand-posres":
        print("restrained heavy atoms:", ligand_posres(*p))
    elif cmd == "add-posres":
        add_posres(*p)
    elif cmd == "index-check":
        index_check(*p)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
