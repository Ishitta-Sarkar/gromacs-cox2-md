#!/usr/bin/env python3
"""Analyse the production trajectory.

Writes CSV/JSON tables to results/ and figures to figures/.

Usage: python scripts/04_analyse.py [workdir]
Requires GROMACS (gmx) on the PATH for trajectory processing and energy
extraction, and MDAnalysis, numpy, pandas, matplotlib.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda
import numpy as np
import pandas as pd
from MDAnalysis.analysis import align
from MDAnalysis.lib.distances import calc_angles, calc_bonds, capped_distance, minimize_vectors
from rdkit import Chem
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mdlib import block_average, parse_xvg, radius_of_gyration  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "work"
STAGE = sys.argv[2] if len(sys.argv) > 2 else "md"   # "md" = production run
MD = WORK / "md"
RES = Path(os.environ.get("RESULTS_DIR", ROOT / "results"))
FIG = Path(os.environ.get("FIGURES_DIR", ROOT / "figures"))
RES.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

HB_DIST = 3.5     # donor-acceptor distance cutoff, A
HB_ANGLE = 150.0  # minimum D-H...A angle, degrees
CONTACT = 4.0     # heavy-atom contact cutoff, A
DISCARD_PS = 0.0  # production frames used from this time on

def residue_offset():
    """GROMACS renumbers residues from 1; return the shift back to PDB numbering."""
    for line in (WORK / "protein_chainA.pdb").read_text().splitlines():
        if line.startswith("ATOM"):
            return int(line[22:26]) - 1
    raise RuntimeError("no ATOM records in protein_chainA.pdb")


OFFSET = residue_offset()

plt.rcParams.update({"figure.dpi": 130, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False})


def gmx(args, stdin=None):
    subprocess.run(["gmx", *args], input=stdin, text=True, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=MD)


# ----------------------------------------------------------------- trajectory
def prepare_trajectory():
    """Protein+ligand only, molecules whole and continuous in time, fitted on the backbone."""
    if (MD / "pl_fit.xtc").exists():
        return
    gmx(["convert-tpr", "-s", f"{STAGE}.tpr", "-n", "../system/index.ndx", "-o", "pl.tpr"], "Protein_CEL\n")
    if STAGE == "md":   # production xtc already holds only Protein_CEL
        src = "md.xtc"
        gmx(["trjconv", "-s", "pl.tpr", "-f", src, "-o", "pl_whole.xtc", "-pbc", "whole"], "0\n")
    else:               # equilibration xtc holds the whole system
        gmx(["trjconv", "-s", f"{STAGE}.tpr", "-f", f"{STAGE}.xtc", "-n", "../system/index.ndx",
             "-o", "pl_in.xtc"], "Protein_CEL\n")
        gmx(["trjconv", "-s", "pl.tpr", "-f", "pl_in.xtc", "-o", "pl_whole.xtc", "-pbc", "whole"], "0\n")
    gmx(["trjconv", "-s", "pl.tpr", "-f", "pl_whole.xtc", "-o", "pl_nojump.xtc", "-pbc", "nojump"], "0\n")
    gmx(["trjconv", "-s", "pl.tpr", "-f", "pl_nojump.xtc", "-o", "pl_fit.xtc", "-fit", "rot+trans"],
        "Backbone\n0\n")


# ------------------------------------------------------------------ analysis
def keep_ligand_with_protein(u):
    """Place the ligand in the periodic image closest to the protein in every
    frame. `gmx trjconv -pbc mol` can put a whole ligand one box vector away
    from the protein in an occasional frame; this transformation removes that."""
    lig = u.select_atoms("resname CEL")
    prot = u.select_atoms("protein")

    def transform(ts):
        vec = lig.center_of_geometry() - prot.center_of_geometry()
        shift = minimize_vectors(vec[None].astype(np.float32), ts.dimensions)[0] - vec
        ts.positions[lig.indices] += shift.astype(np.float32)
        return ts

    u.trajectory.add_transformations(transform)


def structural_series(u, ref):
    prot = u.select_atoms("protein")
    bb = u.select_atoms("backbone")
    ca = u.select_atoms("name CA")
    lig = u.select_atoms("resname CEL and not name H*")
    heavy = u.select_atoms("protein and not name H*")
    bb_ref, lig_ref = ref.select_atoms("backbone").positions.copy(), ref.select_atoms("resname CEL and not name H*").positions.copy()
    ca_ref_all = ref.select_atoms("name CA").positions.copy()
    rows, ca_xyz = [], []
    for ts in u.trajectory:
        # superpose each frame on the reference backbone
        centre = bb.positions.mean(0)
        rot, _ = align.rotation_matrix(bb.positions - centre, bb_ref - bb_ref.mean(0))
        shift = lambda x: (x - centre) @ rot.T + bb_ref.mean(0)  # noqa: E731
        bbp = shift(bb.positions)
        lig_p = shift(lig.positions)
        ca_p = shift(ca.positions)
        ca_xyz.append(ca_p)
        rmsd_bb = np.sqrt(((bbp - bb_ref) ** 2).sum(1).mean())
        rmsd_ca = np.sqrt(((ca_p - ca_ref_all) ** 2).sum(1).mean())
        rmsd_lig = np.sqrt(((lig_p - lig_ref) ** 2).sum(1).mean())
        # ligand internal RMSD: fit on the ligand itself
        lc = lig.positions - lig.positions.mean(0)
        rc = lig_ref - lig_ref.mean(0)
        rot2, rms2 = align.rotation_matrix(lc, rc)
        rg = radius_of_gyration(heavy.positions, heavy.masses)
        com_shift = np.linalg.norm(lig_p.mean(0) - lig_ref.mean(0))
        rows.append((ts.time, rmsd_bb, rmsd_ca, rmsd_lig, rms2, rg, com_shift))
    df = pd.DataFrame(rows, columns=["time_ps", "rmsd_backbone_A", "rmsd_calpha_A",
                                     "rmsd_ligand_in_protein_frame_A", "rmsd_ligand_internal_A",
                                     "rg_protein_heavy_A", "ligand_com_shift_A"])
    ca_xyz = np.array(ca_xyz)
    rmsf = np.sqrt(((ca_xyz - ca_xyz.mean(0)) ** 2).sum(2).mean(0))
    resids = ca.resids + OFFSET
    return df, pd.DataFrame({"resid": resids, "resname": ca.resnames, "rmsf_calpha_A": rmsf})


def crystal_ligand_rmsd(u):
    """Ligand heavy-atom RMSD to the 3LN1 crystal pose (symmetry aware, RDKit).

    Each frame is superposed on the crystal chain A by the N, CA and C atoms of
    all residues before the ligand RMSD is computed without further fitting."""
    crystal_prot = mda.Universe(str(WORK / "protein_chainA.pdb"))
    cry = {(a.resid, a.name): a.position for a in crystal_prot.select_atoms("name N CA C")}
    sel = u.select_atoms("protein and name N CA C")
    keys = [(a.resid + OFFSET, a.name) for a in sel]
    ref_xyz = np.array([cry[k] for k in keys])
    ref_c = ref_xyz.mean(0)
    lig = u.select_atoms("resname CEL and not name H*")
    crystal = Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT / "inputs" / "celecoxib_crystal_3LN1.sdf"),
                                               removeHs=False)[0])
    probe = Chem.RemoveHs(Chem.SDMolSupplier(str(WORK / "celecoxib_H.sdf"), removeHs=False)[0])
    assert probe.GetNumAtoms() == len(lig) == crystal.GetNumAtoms()
    out = []
    for ts in u.trajectory:
        mob = sel.positions
        rot, _ = align.rotation_matrix(mob - mob.mean(0), ref_xyz - ref_c)
        xyz = (lig.positions - mob.mean(0)) @ rot.T + ref_c
        conf = probe.GetConformer()
        for i, p in enumerate(xyz):
            conf.SetAtomPosition(i, p.tolist())
        out.append(rdMolAlign.CalcRMS(probe, crystal))
    return np.array(out)


def hbond_analysis(u):
    """Ligand-protein hydrogen bonds from donor-H...acceptor geometry."""
    lig = u.select_atoms("resname CEL")
    prot = u.select_atoms("protein")
    bonds = {}
    for b in u.bonds:
        i, j = b.atoms
        bonds.setdefault(i.index, []).append(j.index)
        bonds.setdefault(j.index, []).append(i.index)

    def donor_pairs(group):
        pairs = []
        for a in group.select_atoms("not name H*"):
            if a.name[0] in "NO":
                for n in bonds.get(a.index, []):
                    if u.atoms[n].name.startswith("H"):
                        pairs.append((a.index, n))
        return pairs

    def acceptors(group):
        out = []
        for a in group.select_atoms("not name H*"):
            if a.name[0] == "O":
                out.append(a.index)
            elif a.name[0] == "N" and a.resname in ("HID", "HIE", "HIS", "HSD", "HSE") and a.name in ("ND1", "NE2"):
                # histidine nitrogens count as acceptors only when they carry no hydrogen
                if not any(u.atoms[n].name.startswith("H") for n in bonds.get(a.index, [])):
                    out.append(a.index)
            elif a.resname == "CEL" and a.name[0] == "N" and a.name == "N1":
                out.append(a.index)  # pyrazole N (GAFF type nc), no hydrogen
        return out

    lig_don, lig_acc = donor_pairs(lig), acceptors(lig)
    pr_don, pr_acc = donor_pairs(prot), acceptors(prot)
    # Protein histidine acceptors depend on protonation state in the topology.
    records = []
    nframes = len(u.trajectory)
    times = []
    for fi, ts in enumerate(u.trajectory):
        times.append(ts.time)
        box = ts.dimensions
        found = []
        # ligand donors -> protein acceptors
        for d, h in lig_don:
            pairs = capped_distance(u.atoms[d].position, u.atoms[pr_acc].positions, HB_DIST, box=box,
                                    return_distances=False)
            for _, k in pairs:
                a = pr_acc[k]
                ang = calc_angles(u.atoms[d].position[None], u.atoms[h].position[None],
                                  u.atoms[a].position[None], box=box)[0]
                # calc_angles gives the D-H-A angle at H (radians)
                if np.degrees(ang) >= HB_ANGLE:
                    dist = calc_bonds(u.atoms[d].position[None], u.atoms[a].position[None], box=box)[0]
                    found.append(("ligand_donor", d, a, dist, np.degrees(ang)))
        # protein donors -> ligand acceptors
        for a in lig_acc:
            dpos = u.atoms[[d for d, _ in pr_don]].positions
            pairs = capped_distance(u.atoms[a].position, dpos, HB_DIST, box=box, return_distances=False)
            for _, k in pairs:
                d, h = pr_don[k]
                ang = calc_angles(u.atoms[d].position[None], u.atoms[h].position[None],
                                  u.atoms[a].position[None], box=box)[0]
                if np.degrees(ang) >= HB_ANGLE:
                    dist = calc_bonds(u.atoms[d].position[None], u.atoms[a].position[None], box=box)[0]
                    found.append(("protein_donor", d, a, dist, np.degrees(ang)))
        for role, d, a, dist, ang in found:
            records.append((fi, ts.time, role, d, a, dist, ang))
    df = pd.DataFrame(records, columns=["frame", "time_ps", "role", "donor_idx", "acceptor_idx",
                                        "dist_A", "angle_deg"])
    def label(idx):
        at = u.atoms[idx]
        num = at.resid if at.resname == "CEL" else at.resid + OFFSET
        return f"{at.resname}{num if at.resname != 'CEL' else ''}:{at.name}"
    if len(df):
        df["donor"] = df.donor_idx.map(label)
        df["acceptor"] = df.acceptor_idx.map(label)
    return df, np.array(times), nframes


def contact_analysis(u, crystal_pdb):
    lig = u.select_atoms("resname CEL and not name H*")
    prot = u.select_atoms("protein and not name H*")
    counts = {}
    mindist = []
    for ts in u.trajectory:
        pairs, dist = capped_distance(lig.positions, prot.positions, CONTACT, box=ts.dimensions)
        res = {prot[j].resid + OFFSET for _, j in pairs}
        for r in res:
            counts[r] = counts.get(r, 0) + 1
        mindist.append(dist.min() if len(dist) else np.nan)
    n = len(u.trajectory)
    names = {a.resid + OFFSET: a.resname for a in prot}
    # crystal contacts (chain A of 3LN1) for comparison
    cu = mda.Universe(str(crystal_pdb))
    cl = cu.select_atoms("resname CEL and segid A and not name H*")
    cp = cu.select_atoms("protein and segid A and not name H*")
    pairs = capped_distance(cl.positions, cp.positions, CONTACT, return_distances=False)
    crystal = {cp[j].resid for _, j in pairs}
    rows = [(r, names[r], c / n, r in crystal) for r, c in sorted(counts.items())]
    for r in sorted(crystal - set(counts)):
        rows.append((r, "", 0.0, True))
    return pd.DataFrame(rows, columns=["resid", "resname", "contact_occupancy", "in_crystal_contact_shell"]), np.array(mindist)


def energies(stage, terms):
    """Extract energy terms with gmx energy; returns {term: (time, value)}."""
    out = {}
    for term in terms:
        xvg = MD / f"{stage}_{term.replace(' ', '_')}.xvg"
        if not xvg.exists():
            gmx(["energy", "-f", f"{stage}.edr", "-o", xvg.name], f"{term}\n0\n")
        data, _ = parse_xvg(xvg)
        out[term] = (data[:, 0], data[:, 1])
    return out


def main():
    prepare_trajectory()
    u = mda.Universe(str(MD / "pl.tpr"), str(MD / "pl_fit.xtc"))
    keep_ligand_with_protein(u)
    ref = mda.Universe(str(MD / "pl.tpr"), str(MD / "pl_fit.xtc"))   # first frame is the reference
    keep_ligand_with_protein(ref)
    ref.trajectory[0]
    ts_df, rmsf_df = structural_series(u, ref)
    ts_df["rmsd_ligand_vs_crystal_A"] = crystal_ligand_rmsd(u)
    ts_df.to_csv(RES / "timeseries_structure.csv", index=False, float_format="%.4f")
    rmsf_df.to_csv(RES / "rmsf_calpha.csv", index=False, float_format="%.4f")

    hb, times, nframes = hbond_analysis(u)
    hb.to_csv(RES / "hbond_events.csv", index=False, float_format="%.3f")
    per_frame = hb.groupby("frame").size().reindex(range(nframes), fill_value=0)
    pd.DataFrame({"time_ps": times, "n_hbonds": per_frame.values}).to_csv(
        RES / "timeseries_hbonds.csv", index=False)
    if len(hb):
        occ = (hb.assign(pair=hb.donor + " -> " + hb.acceptor).groupby(["pair", "role"])
               .agg(frames=("frame", "nunique"), mean_dist_A=("dist_A", "mean"),
                    mean_angle_deg=("angle_deg", "mean")).reset_index())
        occ["occupancy"] = occ.frames / nframes
        occ = occ.sort_values("occupancy", ascending=False)
    else:
        occ = pd.DataFrame(columns=["pair", "role", "frames", "mean_dist_A", "mean_angle_deg", "occupancy"])
    occ.to_csv(RES / "hbond_occupancy.csv", index=False, float_format="%.3f")

    contacts, mind = contact_analysis(u, WORK / "3LN1.pdb")
    contacts.to_csv(RES / "ligand_contacts.csv", index=False, float_format="%.3f")

    # Energies / equilibration diagnostics
    eq = {}
    for st, terms in (("nvt", ["Temperature", "Pressure"]), ("npt", ["Temperature", "Pressure", "Density"]),
                      ("md", ["Temperature", "Pressure", "Density", "Potential", "Conserved-En."])):
        try:
            eq[st] = energies(st, terms)
        except Exception as exc:  # pragma: no cover
            print("energy extraction failed for", st, exc)
    # Summary
    t_ns = ts_df.time_ps / 1000
    half = len(ts_df) // 2
    s = {
        "production_ns": float(ts_df.time_ps.iloc[-1] / 1000),
        "frames": int(len(ts_df)),
        "frame_interval_ps": float(ts_df.time_ps.diff().median()),
        "backbone_rmsd_A": {"mean": float(ts_df.rmsd_backbone_A.mean()), "last": float(ts_df.rmsd_backbone_A.iloc[-1]),
                            "max": float(ts_df.rmsd_backbone_A.max()),
                            "mean_second_half": float(ts_df.rmsd_backbone_A.iloc[half:].mean())},
        "ligand_rmsd_protein_frame_A": {"mean": float(ts_df.rmsd_ligand_in_protein_frame_A.mean()),
                                        "max": float(ts_df.rmsd_ligand_in_protein_frame_A.max()),
                                        "mean_second_half": float(ts_df.rmsd_ligand_in_protein_frame_A.iloc[half:].mean())},
        "ligand_rmsd_vs_crystal_A": {"first": float(ts_df.rmsd_ligand_vs_crystal_A.iloc[0]),
                                     "mean": float(ts_df.rmsd_ligand_vs_crystal_A.mean()),
                                     "max": float(ts_df.rmsd_ligand_vs_crystal_A.max()),
                                     "last": float(ts_df.rmsd_ligand_vs_crystal_A.iloc[-1])},
        "ligand_internal_rmsd_A_mean": float(ts_df.rmsd_ligand_internal_A.mean()),
        "rg_protein_A": {"mean": float(ts_df.rg_protein_heavy_A.mean()), "sd": float(ts_df.rg_protein_heavy_A.std())},
        "hbonds_mean_per_frame": float(per_frame.mean()),
        "hbonds_frac_frames_with_any": float((per_frame > 0).mean()),
        "min_ligand_protein_distance_A": {"min": float(np.nanmin(mind)), "max": float(np.nanmax(mind))},
        "rmsf_calpha_A": {"mean": float(rmsf_df.rmsf_calpha_A.mean()), "max": float(rmsf_df.rmsf_calpha_A.max()),
                          "max_resid": int(rmsf_df.resid[rmsf_df.rmsf_calpha_A.idxmax()])},
        "contacts": {
            "crystal_shell_residues": int(contacts.in_crystal_contact_shell.sum()),
            "crystal_shell_residues_with_occupancy_at_least_0.5": int(
                ((contacts.contact_occupancy >= 0.5) & contacts.in_crystal_contact_shell).sum()),
            "residues_in_contact_but_not_in_crystal_shell": int(
                ((contacts.contact_occupancy > 0) & ~contacts.in_crystal_contact_shell).sum()),
        },
        "top_hbonds": occ.head(5).to_dict("records"),
    }
    if len(ts_df) >= 20:
        m, e = block_average(ts_df.rmsd_backbone_A.values, 5)
        s["backbone_rmsd_block_mean_sem_A"] = [m, e]
    (RES / "analysis_summary.json").write_text(json.dumps(s, indent=2))

    # ---------------------------------------------------------------- figures
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    ax[0].plot(t_ns, ts_df.rmsd_backbone_A, label="backbone", lw=1)
    ax[0].plot(t_ns, ts_df.rmsd_calpha_A, label="C-alpha", lw=1)
    ax[0].set(xlabel="time (ns)", ylabel="RMSD (Å)", title="Protein RMSD to start of production")
    ax[0].legend(frameon=False)
    ax[1].plot(t_ns, ts_df.rmsd_ligand_in_protein_frame_A, label="celecoxib, protein-fitted", lw=1)
    ax[1].plot(t_ns, ts_df.rmsd_ligand_internal_A, label="celecoxib, ligand-fitted", lw=1)
    ax[1].plot(t_ns, ts_df.rmsd_ligand_vs_crystal_A, label="celecoxib vs crystal pose", lw=1, ls="--")
    ax[1].set(xlabel="time (ns)", ylabel="RMSD (Å)", title="Ligand heavy-atom RMSD")
    ax[1].legend(frameon=False)
    fig.tight_layout(); fig.savefig(FIG / "rmsd.png"); plt.close(fig)

    site = set(contacts.loc[contacts.in_crystal_contact_shell, "resid"])
    fig, ax = plt.subplots(figsize=(9, 3))
    ax.plot(rmsf_df.resid, rmsf_df.rmsf_calpha_A, lw=1, color="0.3")
    for r in site:
        ax.axvline(r, color="tab:red", alpha=0.25, lw=0.8)
    ax.set(xlabel="residue number (3LN1 numbering)", ylabel="RMSF (Å)",
           title="C-alpha RMSF (red: residues within 4 Å of celecoxib in the crystal)")
    fig.tight_layout(); fig.savefig(FIG / "rmsf.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 3))
    ax.plot(t_ns, ts_df.rg_protein_heavy_A, lw=1)
    ax.set(xlabel="time (ns)", ylabel="Rg (Å)", title="Radius of gyration, protein heavy atoms")
    fig.tight_layout(); fig.savefig(FIG / "radius_of_gyration.png"); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), gridspec_kw={"width_ratios": [1.3, 1]})
    ax[0].step(t_ns, per_frame.values, where="mid", lw=0.8)
    ax[0].set(xlabel="time (ns)", ylabel="H-bonds", title="Celecoxib-protein hydrogen bonds per frame")
    ax[0].set_ylim(bottom=0)
    top = occ.head(8).iloc[::-1]
    ax[1].barh(top.pair, top.occupancy * 100, color="tab:blue")
    ax[1].set(xlabel="occupancy (% of frames)", title="Most persistent")
    ax[1].tick_params(axis="y", labelsize=7)
    fig.tight_layout(); fig.savefig(FIG / "hbonds.png"); plt.close(fig)

    c = contacts.sort_values("contact_occupancy", ascending=False).head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(5, 4.5))
    ax.barh([f"{n}{r}" for r, n in zip(c.resid, c.resname)], c.contact_occupancy * 100,
            color=["tab:red" if x else "0.6" for x in c.in_crystal_contact_shell])
    ax.set(xlabel="occupancy (% of frames, heavy atoms within 4 Å)",
           title="Residues in contact with celecoxib\n(red: also in crystal contact shell)")
    fig.tight_layout(); fig.savefig(FIG / "ligand_contacts.png"); plt.close(fig)

    # equilibration and production diagnostics
    fig, ax = plt.subplots(2, 3, figsize=(10, 5))
    for col, st in enumerate(("nvt", "npt", "md")):
        if st not in eq:
            continue
        t, T = eq[st]["Temperature"]
        ax[0, col].plot(t / 1000, T, lw=0.8)
        ax[0, col].set(title=f"{st.upper()} temperature", ylabel="K")
        ax[0, col].axhline(300, color="k", lw=0.5, ls=":")
        key = "Density" if "Density" in eq[st] else "Pressure"
        t, y = eq[st][key]
        ax[1, col].plot(t / 1000, y, lw=0.8)
        ax[1, col].set(title=f"{st.upper()} {key.lower()}", ylabel="kg/m³" if key == "Density" else "bar",
                       xlabel="time (ns)")
    fig.tight_layout(); fig.savefig(FIG / "equilibration_and_production.png"); plt.close(fig)

    if "md" in eq:
        d = {k: {"mean": float(v[1].mean()), "sd": float(v[1].std())} for k, v in eq["md"].items()}
        d["conserved_drift_per_ns_kJmol"] = float(np.polyfit(eq["md"]["Conserved-En."][0] / 1000,
                                                            eq["md"]["Conserved-En."][1], 1)[0])
        (RES / "production_energies.json").write_text(json.dumps(d, indent=2))
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    main()
