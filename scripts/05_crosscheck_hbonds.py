#!/usr/bin/env python3
"""Cross-check the hydrogen-bond counting against `gmx hbond-legacy`.

GROMACS counts a bond when the donor-acceptor distance is at most 0.35 nm and
the H-donor...acceptor angle (angle at the donor) is at most 30 degrees, with
every N and O atom allowed as acceptor. The same criteria are applied here
with an independent implementation, and the per-frame counts are compared.
The analysis in 04_analyse.py uses a stricter D-H...A >= 150 degree criterion
and a narrower acceptor set, so its counts are expected to be lower.

Usage: python scripts/05_crosscheck_hbonds.py [workdir]
"""
import json
import subprocess
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import calc_angles, capped_distance

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mdlib import parse_xvg  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "work"
MD = WORK / "md"


def main():
    # pl.tpr and pl_fit.xtc (protein + ligand only) are written by 04_analyse.py
    subprocess.run(["gmx", "hbond-legacy", "-s", "pl.tpr", "-f", "pl_fit.xtc", "-num", "hbnum_legacy.xvg",
                    "-r", "0.35", "-a", "30", "-nomerge"], input="CEL\nProtein\n", text=True, cwd=MD,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    ref, _ = parse_xvg(MD / "hbnum_legacy.xvg")

    u = mda.Universe(str(MD / "pl.tpr"), str(MD / "pl_fit.xtc"))
    nb = {}
    for b in u.bonds:
        i, j = (a.index for a in b.atoms)
        nb.setdefault(i, []).append(j)
        nb.setdefault(j, []).append(i)
    is_h = np.array([n.startswith("H") for n in u.atoms.names])
    heavy_no = np.array([n[0] in "NO" and not h for n, h in zip(u.atoms.names, is_h)])
    lig = np.array([r == "CEL" for r in u.atoms.resnames])
    donors = [(i, h) for i in np.where(heavy_no)[0] for h in nb.get(i, []) if is_h[h]]
    counts = []
    for ts in u.trajectory:
        pos, box, n = u.atoms.positions, ts.dimensions, 0
        for d, h in donors:
            others = np.where(heavy_no & (lig != lig[d]))[0]
            pairs, _ = capped_distance(pos[d][None], pos[others], 3.5, box=box)
            for _, k in pairs:
                a = others[k]
                ang = np.degrees(calc_angles(pos[h][None], pos[d][None], pos[a][None], box=box)[0])
                if ang <= 30.0:
                    n += 1
        counts.append(n)
    counts = np.array(counts)
    ref_n = ref[:, 1]
    both = {"frames_mine": int(len(counts)), "frames_gmx": int(len(ref_n)),
            "mean_mine": float(counts.mean()), "mean_gmx": float(ref_n.mean())}
    if len(ref_n) == len(counts):
        both["identical_frames_fraction"] = float((counts == ref_n).mean())
        both["max_abs_difference"] = float(np.abs(counts - ref_n).max())
    (ROOT / "results" / "hbond_crosscheck.json").write_text(json.dumps(both, indent=2))
    print(json.dumps(both, indent=2))


if __name__ == "__main__":
    main()
