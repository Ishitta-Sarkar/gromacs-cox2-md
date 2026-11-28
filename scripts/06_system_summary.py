#!/usr/bin/env python3
"""Collect the set-up and equilibration numbers quoted in the README from the
GROMACS files, and write results/system_summary.json.

Usage: python scripts/06_system_summary.py [workdir]
Needs gmx on the PATH (to extract energy terms from the .edr files).
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mdlib import parse_xvg  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "work"
SYS, MD = WORK / "system", WORK / "md"


def count_molecules(top):
    text = Path(top).read_text().split("[ molecules ]")[1]
    out = {}
    for line in text.splitlines():
        f = line.split()
        if len(f) == 2 and not line.startswith(";"):
            out[f[0]] = int(f[1])
    return out


def edr_term(stage, term):
    out = MD / f"{stage}_{term}.xvg"
    subprocess.run(["gmx", "energy", "-f", f"{stage}.edr", "-o", out.name], input=f"{term}\n0\n", text=True,
                   cwd=MD, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return parse_xvg(out)[0]


def main():
    mols = count_molecules(SYS / "topol.top")
    n_atoms = int((SYS / "solv_ions.gro").read_text().splitlines()[1])
    pdb2gmx = (SYS / "pdb2gmx.log").read_text()
    his = re.findall(r"Will use (HIS[DEHP]) for residue", pdb2gmx)
    em = (MD / "em.log").read_text()
    steps = int(re.search(r"converged to Fmax < [\d.]+ in (\d+) steps", em).group(1))
    fmax = float(re.search(r"Maximum force\s+=\s+([-\d.e+]+)", em).group(1))
    epot = float(re.search(r"Potential Energy\s+=\s+([-\d.e+]+)", em).group(1))
    box = [float(x) for x in (MD / "npt.gro").read_text().splitlines()[-1].split()[:3]]
    eq = {}
    for stage, terms in (("nvt", ["Temperature", "Pressure"]), ("npt", ["Temperature", "Pressure", "Density"])):
        for term in terms:
            d = edr_term(stage, term)
            half = len(d) // 2
            eq[f"{stage}_{term.lower()}_second_half_mean"] = float(d[half:, 1].mean())
    summary = {
        "total_atoms": n_atoms,
        "molecules": mols,
        "protein_total_charge_e": float(re.search(r"Total charge ([-\d.]+) e", pdb2gmx).group(1)),
        "histidine_states": {k: his.count(k) for k in ("HISD", "HISE", "HISH")},
        "disulfide_bonds": len(re.findall(r"Linking CYS-", pdb2gmx)),
        "minimisation": {"steps_to_converge": steps, "max_force_kJ_mol_nm": fmax, "potential_energy_kJ_mol": epot,
                         "force_tolerance_kJ_mol_nm": 500.0},
        "box_vectors_after_npt_nm": box,
        "equilibration_second_half_means": eq,
    }
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "system_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
