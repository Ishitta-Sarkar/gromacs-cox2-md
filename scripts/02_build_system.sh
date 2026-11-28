#!/usr/bin/env bash
# Build the solvated, neutralised COX-2/celecoxib system with GROMACS.
# Force fields: AMBER99SB-ILDN (protein), TIP3P (water), GAFF2/AM1-BCC (ligand).
# Usage: scripts/02_build_system.sh [workdir]
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(realpath "${1:-$ROOT/work}")
cd "$WORK"
mkdir -p system
cd system

# 1. Protein topology (disulfides are detected from SG-SG distances;
#    hydrogens in the input are ignored and rebuilt).
gmx pdb2gmx -f ../protein_chainA.pdb -o protein.gro -p topol.top -i posre.itp \
    -ff amber99sb-ildn -water tip3p -ignh > pdb2gmx.log 2>&1

# 2. Ligand: add GAFF2 atom types and the molecule to the topology.
cp ../ligand/CEL.acpype/CEL_GMX.itp CEL.itp
cp ../ligand/CEL.acpype/CEL_GMX.gro CEL.gro
python3 "$ROOT/scripts/topology_tools.py" add-ligand topol.top CEL.itp

# 3. Combine coordinates: protein + ligand.
python3 "$ROOT/scripts/topology_tools.py" merge-gro protein.gro CEL.gro complex.gro

# 4. Box (rhombic dodecahedron, 1.0 nm solute-to-wall), solvent, neutralise at 0.15 M.
gmx editconf -f complex.gro -o boxed.gro -bt dodecahedron -d 1.0 -c > editconf.log 2>&1
gmx solvate -cp boxed.gro -cs spc216.gro -o solv.gro -p topol.top > solvate.log 2>&1
gmx grompp -f "$ROOT/mdp/ions.mdp" -c solv.gro -p topol.top -o ions.tpr -maxwarn 1 > grompp_ions.log 2>&1
echo SOL | gmx genion -s ions.tpr -o solv_ions.gro -p topol.top \
    -pname NA -nname CL -neutral -conc 0.15 > genion.log 2>&1

# 5. Ligand position restraints (heavy atoms) and index groups.
python3 "$ROOT/scripts/topology_tools.py" ligand-posres CEL_mol.itp posre_CEL.itp
python3 "$ROOT/scripts/topology_tools.py" add-posres topol.top posre_CEL.itp
gmx make_ndx -f solv_ions.gro -o index.ndx > make_ndx.log 2>&1 <<EOF
"Protein" | "CEL"
q
EOF
python3 "$ROOT/scripts/topology_tools.py" index-check index.ndx
echo "System written to $WORK/system"
