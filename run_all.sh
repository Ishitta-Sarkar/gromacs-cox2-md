#!/usr/bin/env bash
# Run the whole workflow: inputs, ligand parameters, system, MD, analysis, tests.
# Needs the conda environment from environment.yml to be active:
#     conda env create -f environment.yml && conda activate cox2-md
# Environment variables: PROD_NS (production length in ns, default 10),
#                        NTOMP (OpenMP threads), WORK (scratch directory, default ./work)
set -euo pipefail
cd "$(dirname "$0")"
WORK=${WORK:-$PWD/work}
export PROD_NS=${PROD_NS:-10}

python scripts/00_prepare_inputs.py "$WORK"
scripts/01_ligand_params.sh "$WORK"
scripts/02_build_system.sh "$WORK"
scripts/03_run_md.sh "$WORK"
python scripts/04_analyse.py "$WORK"
python scripts/05_crosscheck_hbonds.py "$WORK"
python scripts/06_system_summary.py "$WORK"
python -m pytest -q tests
