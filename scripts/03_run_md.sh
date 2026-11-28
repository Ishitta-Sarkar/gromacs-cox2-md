#!/usr/bin/env bash
# Minimisation, NVT and NPT equilibration, and production MD.
# Usage: scripts/03_run_md.sh [workdir]
# Environment: PROD_NS   production length in ns (default 10)
#              NTOMP     OpenMP threads for mdrun (default: all cores)
#              NTMPI     thread-MPI ranks (default 1)
# Every stage restarts from its checkpoint if it was interrupted, and stages
# whose output already exists are skipped.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(realpath "${1:-$ROOT/work}")
PROD_NS=${PROD_NS:-10}
NTMPI=${NTMPI:-1}
NTOMP=${NTOMP:-$(nproc)}
MDRUN="gmx mdrun -ntmpi $NTMPI -ntomp $NTOMP -pin on"
mkdir -p "$WORK/md"
cd "$WORK/md"
SYS=../system

run_stage () {   # name mdp coordinates [-r reference]
    local name=$1 mdp=$2 coords=$3; shift 3
    if [[ -f $name.gro ]]; then echo "skip $name (done)"; return; fi
    if [[ ! -f $name.tpr ]]; then
        gmx grompp -f "$mdp" -c "$coords" -p $SYS/topol.top -n $SYS/index.ndx \
            -o $name.tpr "$@" > grompp_$name.log 2>&1
    fi
    if [[ -f $name.cpt ]]; then
        $MDRUN -deffnm $name -cpi $name.cpt > mdrun_$name.log 2>&1
    else
        $MDRUN -deffnm $name > mdrun_$name.log 2>&1
    fi
}

run_stage em  "$ROOT/mdp/em.mdp"  $SYS/solv_ions.gro
run_stage nvt "$ROOT/mdp/nvt.mdp" em.gro -r em.gro
run_stage npt "$ROOT/mdp/npt.mdp" nvt.gro -t nvt.cpt -r nvt.gro

# Production: set the length from PROD_NS (2 fs steps).
STEPS=$(python3 -c "print(int($PROD_NS*500000))")
sed "s/^nsteps .*/nsteps        = $STEPS/" "$ROOT/mdp/md.mdp" > md_run.mdp
if [[ ! -f md.tpr ]]; then
    gmx grompp -f md_run.mdp -c npt.gro -t npt.cpt -p $SYS/topol.top -n $SYS/index.ndx \
        -o md.tpr > grompp_md.log 2>&1
fi
if [[ ! -f md.gro ]]; then
    if [[ -f md.cpt ]]; then
        $MDRUN -deffnm md -cpi md.cpt > mdrun_md.log 2>&1
    else
        $MDRUN -deffnm md > mdrun_md.log 2>&1
    fi
fi
echo "done: $WORK/md/md.xtc"
