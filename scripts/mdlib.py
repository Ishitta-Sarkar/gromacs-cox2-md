"""Helper functions for the analysis (kept free of file I/O where possible so
they can be unit-tested on synthetic data)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------- file parsing


def parse_xvg(path):
    """Read a GROMACS .xvg file.

    Returns (data, meta) where data is an (n, ncols) float array and meta holds
    the title, axis labels and legend entries."""
    meta = {"title": "", "xlabel": "", "ylabel": "", "legend": []}
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        if line.startswith("@"):
            m = re.match(r'@\s+title\s+"(.*)"', line)
            if m:
                meta["title"] = m.group(1)
            m = re.match(r'@\s+xaxis\s+label\s+"(.*)"', line)
            if m:
                meta["xlabel"] = m.group(1)
            m = re.match(r'@\s+yaxis\s+label\s+"(.*)"', line)
            if m:
                meta["ylabel"] = m.group(1)
            m = re.match(r'@\s+s\d+\s+legend\s+"(.*)"', line)
            if m:
                meta["legend"].append(m.group(1))
            continue
        rows.append([float(x) for x in line.split()])
    return np.array(rows), meta


def parse_mdp(path):
    """Parse a .mdp file into a dict of lower-case keys (underscores -> hyphens)."""
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.split(";")[0].strip()
        if not line or "=" not in line:
            continue
        k, v = (s.strip() for s in line.split("=", 1))
        out[k.lower().replace("_", "-")] = v
    return out


def itp_charge(path):
    """Sum of the charges in the [ atoms ] block of a GROMACS itp file."""
    text = Path(path).read_text()
    block = re.search(r"\[ *atoms *\]\n(.*?)\n\s*\n", text, re.S).group(1)
    q = 0.0
    n = 0
    for line in block.splitlines():
        if line.startswith(";") or not line.strip():
            continue
        q += float(line.split(";")[0].split()[6])
        n += 1
    return q, n


# ------------------------------------------------------------------- geometry


def kabsch_rmsd(p, q, fit=True):
    """RMSD between coordinate sets p and q (n x 3). With fit=True the sets are
    optimally superposed first (Kabsch algorithm, no weights)."""
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    if p.shape != q.shape:
        raise ValueError("shape mismatch")
    if not fit:
        return float(np.sqrt(((p - q) ** 2).sum(1).mean()))
    pc, qc = p - p.mean(0), q - q.mean(0)
    h = pc.T @ qc
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1, 1, d]) @ u.T
    return float(np.sqrt(((pc @ r.T - qc) ** 2).sum(1).mean()))


def radius_of_gyration(pos, masses):
    pos = np.asarray(pos, float)
    m = np.asarray(masses, float)
    com = (pos * m[:, None]).sum(0) / m.sum()
    return float(np.sqrt((m * ((pos - com) ** 2).sum(1)).sum() / m.sum()))


def hbond_geometry(d, h, a, max_da=3.5, min_angle=150.0):
    """Hydrogen-bond test for one donor-H...acceptor triple (positions in A).

    A bond is counted when the donor-acceptor distance is <= max_da and the
    D-H...A angle is >= min_angle degrees. Returns (is_bond, distance, angle)."""
    d, h, a = (np.asarray(x, float) for x in (d, h, a))
    da = np.linalg.norm(a - d)
    v1, v2 = d - h, a - h
    cosang = v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2))
    ang = float(np.degrees(np.arccos(np.clip(cosang, -1, 1))))
    return bool(da <= max_da and ang >= min_angle), float(da), ang


def occupancy(series):
    """Fraction of frames in which a boolean series is True."""
    s = np.asarray(series, bool)
    return float(s.mean()) if s.size else 0.0


def block_average(x, n_blocks=5):
    """Mean and standard error of the block means (simple blocking)."""
    x = np.asarray(x, float)
    n = len(x) // n_blocks
    if n == 0:
        raise ValueError("series shorter than number of blocks")
    means = x[: n * n_blocks].reshape(n_blocks, n).mean(1)
    return float(means.mean()), float(means.std(ddof=1) / np.sqrt(n_blocks))
