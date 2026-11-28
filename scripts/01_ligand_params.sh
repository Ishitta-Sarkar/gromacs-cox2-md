#!/usr/bin/env bash
# Celecoxib parameters: GAFF2 atom types, AM1-BCC charges (AmberTools
# antechamber/sqm), converted to GROMACS format with acpype.
# Usage: scripts/01_ligand_params.sh [workdir]
set -euo pipefail
WORK=$(realpath "${1:-work}")
mkdir -p "$WORK/ligand"
cd "$WORK/ligand"
cp ../celecoxib_H.sdf .
antechamber -i celecoxib_H.sdf -fi mdl -o CEL.mol2 -fo mol2 \
            -c bcc -nc 0 -at gaff2 -rn CEL -s 2 > antechamber.log 2>&1
parmchk2 -i CEL.mol2 -f mol2 -o CEL.frcmod -s gaff2 > parmchk2.log 2>&1
# acpype reuses the AM1-BCC charges already written to the mol2 file.
acpype -i CEL.mol2 -b CEL -n 0 -a gaff2 -c user -o gmx > acpype.log 2>&1
ls CEL.acpype
