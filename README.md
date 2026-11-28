# Molecular dynamics of the COX-2/celecoxib complex with GROMACS

A scripted GROMACS workflow for the cyclooxygenase-2 (COX-2) complex with
celecoxib. It starts from the top-ranked AutoDock Vina pose of the
[redocking study](https://github.com/Ishitta-Sarkar/cox2-celecoxib-redocking)
(heavy-atom RMSD 0.509 Å to the crystal pose, Vina score −12.263 kcal/mol),
builds a solvated and neutralised system, and takes it through energy
minimisation, NVT and NPT equilibration and a short unrestrained production
run. The trajectory is then analysed for backbone RMSD, per-residue RMSF, radius
of gyration, ligand RMSD and the hydrogen bonds between celecoxib and the
protein.

**This is a short, single-replica simulation (0.3 ns of production).** It
shows that the workflow runs end to end and that the docked pose is stable on
that timescale. It does not sample binding or unbinding, it is not converged,
and it makes no statement about binding free energy or selectivity. See
[What was run here](#what-was-run-here-and-what-was-not) and
[Limitations](#limitations).

## What was run here, and what was not

| Step | Status |
|---|---|
| Protein and ligand preparation (`scripts/00_prepare_inputs.py`) | Executed |
| Ligand parameters: GAFF2 atom types, AM1-BCC charges (`scripts/01_ligand_params.sh`) | Executed |
| System building: topology, box, solvent, ions (`scripts/02_build_system.sh`) | Executed |
| Energy minimisation, NVT (100 ps), NPT (200 ps) (`scripts/03_run_md.sh`) | Executed |
| Production MD | Executed for 0.3 ns only (the script default is 10 ns) |
| Analysis, figures and checks (`scripts/04_analyse.py`, `05_crosscheck_hbonds.py`, `06_system_summary.py`, `07_discarded_run_summary.py`) | Executed on the 0.3 ns trajectory |
| Unit tests, and `grompp` checks of every `.mdp` file on celecoxib in water | Executed, all passing |
| Continuous integration on GitHub | Defined in `.github/workflows/tests.yml`; not run before publication |
| Longer production runs, independent replicas, a dimer or heme-containing system, free-energy calculations | **Not run.** These need more compute than was used here and are left to anyone running the workflow on their own hardware (see [Running longer](#running-longer-on-your-own-hardware)). |

Everything was run on one Linux workstation with 8 CPU cores and no GPU,
using GROMACS 2026.3 (mixed precision, thread-MPI).

## System and methods

**Protein.** Chain A of PDB [3LN1](https://www.rcsb.org/structure/3LN1)
(X-ray, 2.40 Å), residues 18 to 569 (552 residues, no gaps). The protein in this
entry is **murine** COX-2 (*Mus musculus*, UniProt Q05769), not the human
enzyme. Heme, the N-acetylglucosamine glycans, the detergent, all
crystallographic waters, chain B and the crystallographic celecoxib were
removed. Hydrogens in the input were discarded and rebuilt by `gmx pdb2gmx`.
Termini are charged (NH3⁺ and COO⁻). The five disulfide bonds present in the
crystal (Cys21–Cys32, Cys22–Cys145, Cys26–Cys42, Cys44–Cys54, Cys555–Cys561)
were detected and bonded by `pdb2gmx`. Histidine protonation states were chosen
by `pdb2gmx` from the local hydrogen-bonding environment: 13 HIE, 2 HID and 2
HIP among the 17 histidines. They were not checked residue by residue.

**Ligand.** Celecoxib (neutral, C17H14F3N3O2S, 40 atoms) starts from the
top-ranked Vina pose (`inputs/celecoxib_vina_pose1_heavy_atoms.sdf`). Bond orders
were assigned from the SMILES string
`Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F`, hydrogens were added with
RDKit, and only the new hydrogens were relaxed with MMFF94 (heavy atoms fixed at
the docked positions). GAFF2 atom types and AM1-BCC partial charges were
assigned with `antechamber` and `parmchk2` (AmberTools 26.0) and converted to
GROMACS format with `acpype`. The parameters are in `ligand/`
(`CEL_gaff2_am1bcc.mol2`, `CEL_gaff2.frcmod`, `CEL_atomtypes.itp`,
`CEL_mol.itp`). The charges sum to zero (checked by a test).

**Force fields.** AMBER99SB-ILDN for the protein, TIP3P water, GAFF2 for the
ligand, and the standard GROMACS Na⁺ and Cl⁻ ion parameters.

**Box and solvent.** Rhombic dodecahedron with at least 1.0 nm between the
solute and the box edge, solvated with 19,914 water molecules and neutralised
with 64 Na⁺ and 63 Cl⁻ ions (about 0.15 M NaCl). The system has 68,765 atoms.
After NPT equilibration the box vectors were 9.887 × 9.887 × 6.991 nm.

**Minimisation.** Steepest descent, force tolerance 500 kJ mol⁻¹ nm⁻¹; it
converged in 3,246 steps (final maximum force 456 kJ mol⁻¹ nm⁻¹).

**Equilibration.** NVT for 100 ps, then NPT for 200 ps, both with 2 fs steps and
position restraints (1000 kJ mol⁻¹ nm⁻² on all protein heavy atoms and on the 26
ligand heavy atoms). Velocities were generated at 300 K (seed 2026). Temperature:
V-rescale, 300 K, τ = 0.1 ps, protein plus ligand and solvent as two coupling
groups. Pressure (NPT): C-rescale, isotropic, 1 bar, τ = 2 ps, compressibility
4.5 × 10⁻⁵ bar⁻¹.

**Production.** No restraints, 2 fs steps, 300 K and 1 bar with the same
thermostat and barostat, all bonds to hydrogen constrained (LINCS, order 4, one
iteration). Frames of protein and ligand were written every 10 ps.

**Non-bonded interactions (all stages).** Verlet cut-off scheme, 1.0 nm cut-offs
for Coulomb and van der Waals (potential-shift), particle-mesh Ewald
electrostatics (order 4, grid spacing 0.12 nm), long-range dispersion correction
for energy and pressure. The `.mdp` files are in `mdp/`.

**Analysis (`scripts/04_analyse.py`, MDAnalysis).** Molecules were made whole and
centred with `gmx trjconv`. Every frame was superposed on the backbone of the
first production frame.
- *RMSD:* protein backbone and Cα RMSD to the first production frame; celecoxib
  heavy-atom RMSD in the protein-fitted frame (so it includes translation and
  rotation of the ligand in the pocket), and after fitting on the ligand itself
  (internal motion only). The ligand RMSD to the **crystal** pose is computed
  after superposing the protein N, Cα and C atoms on the 3LN1 coordinates, with
  a symmetry-aware RMSD (RDKit), as in the redocking study.
- *RMSF:* per-residue Cα fluctuation about the mean position over the whole
  production trajectory.
- *Radius of gyration:* mass-weighted, protein heavy atoms.
- *Hydrogen bonds:* donor–hydrogen–acceptor triples between celecoxib and the
  protein, counted when the donor–acceptor distance is at most 3.5 Å and the
  D–H···A angle is at least 150°. Donors are N–H and O–H groups. Acceptors are
  all oxygens, the pyrazole nitrogen of celecoxib and histidine ring nitrogens
  that carry no hydrogen. Water-mediated hydrogen bonds are not counted.
- *Contacts:* a residue is in contact when any heavy atom is within 4 Å of a
  celecoxib heavy atom. The occupancy is compared with the contact shell in the
  3LN1 crystal structure.

Residue numbers in the tables and figures are those of the 3LN1 file. Much of
the COX literature uses mature-protein numbering, which is the 3LN1 number plus
14 for the residues named below (for example Arg499 is Arg513, Val509 is Val523,
Ser516 is Ser530, Tyr341 is Tyr355, Leu338 is Leu352, Ser339 is Ser353, Phe504 is Phe518 and
Gln178 is Gln192). This offset was inferred from matching residue types, not from
an alignment, and was not checked for every residue.

## Results

All values below are produced by `scripts/04_analyse.py`, `05_crosscheck_hbonds.py`
and `06_system_summary.py` and are stored in `results/`. The production
trajectory is **0.3 ns (31 frames, one every 10 ps)**. It was set
up for 0.5 ns and stopped at about 303 ps because the machine became too slow to
finish in a reasonable time; the analysed frames end at 300 ps.

### Equilibration and production quality (`results/system_summary.json`, `results/production_energies.json`)

| Quantity | Value |
|---|---|
| System | 68,765 atoms: protein (8,856), celecoxib (40), 19,914 waters, 64 Na⁺, 63 Cl⁻ |
| Minimisation | converged in 3,246 steps, maximum force 456 kJ mol⁻¹ nm⁻¹ |
| Box after NPT | 9.887 × 9.887 × 6.991 nm (rhombic dodecahedron) |
| NVT, second half, mean temperature | 299.92 K |
| NPT, second half, mean temperature / density | 300.10 K / 1034.6 kg m⁻³ |
| Production temperature | 300.02 ± 1.56 K (mean ± SD of the saved energy frames) |
| Production pressure | -5.3 ± 120 bar |
| Production density | 1032.8 ± 1.8 kg m⁻³ |
| Potential energy | -909,800 ± 1,165 kJ mol⁻¹ |
| Conserved energy | -733,066 ± 219 kJ mol⁻¹; linear drift 631 kJ mol⁻¹ ns⁻¹ |
| LINCS warnings in production | none (`results/logs/mdrun_md_stderr.log`) |

The pressure fluctuates by more than 100 bar from frame to frame, as expected for
a system of this size, so its mean says little over 0.3 ns. The energy files
cover the whole production run (to about 303 ps), whereas the structural
analysis uses the 31 frames up to 300 ps. The conserved-energy drift is
discussed under [Limitations](#limitations).

### Structure and dynamics (`results/analysis_summary.json`)

| Quantity | Value |
|---|---|
| Protein backbone RMSD to the first production frame | mean 1.00 Å, last 1.18 Å, maximum 1.21 Å |
| Celecoxib heavy-atom RMSD, protein-fitted | mean 0.71 Å, maximum 1.25 Å |
| Celecoxib heavy-atom RMSD, ligand-fitted (internal motion) | mean 0.49 Å |
| Celecoxib RMSD to the 3LN1 crystal pose | first frame 0.86 Å, mean 0.86 Å, maximum 1.47 Å, last 0.72 Å |
| Radius of gyration (protein heavy atoms) | 24.37 ± 0.09 Å |
| Cα RMSF | mean 0.61 Å, maximum 1.62 Å (residue 36) |
| Closest celecoxib–protein heavy-atom distance | 2.65 to 2.98 Å across frames |
| Crystal contact shell (heavy atoms within 4 Å in 3LN1) | 20 residues; 17 of them in contact in at least half of the frames; 4 further residues touch the ligand during the run (`results/ligand_contacts.csv`) |

The backbone RMSD is 0.80 Å at the first saved frame (10 ps) and stays between
0.80 and 1.21 Å for the rest of the 0.3 ns, so on this timescale the protein has
not moved far from its starting structure. It has not plateaued convincingly
within 0.3 ns either, so no statement about equilibrium can be made. The ligand stays in the
binding site, with an RMSD to the crystal pose that never exceeds
1.47 Å. The Cα RMSF is highest near the N-terminus of the
modelled chain (residues 35, 36, 37, 39 and 46 are the five largest values in
`results/rmsf_calpha.csv`).

![Protein and ligand RMSD](figures/rmsd.png)

![Cα RMSF](figures/rmsf.png)

![Radius of gyration](figures/radius_of_gyration.png)

### Hydrogen bonds between celecoxib and the protein

With the criteria given under Methods, celecoxib made on average
1.90 hydrogen bonds per frame to the protein, and at least one in
96.8% of the frames. All of them involve the
sulfonamide group, which sits in the side pocket.

| Hydrogen bond (3LN1 residue numbers) | Occupancy | Mean D···A distance (Å) | Mean D–H···A angle (°) |
|---|---:|---:|---:|
| ARG499:NH1 -> celecoxib O1 | 67.7% | 3.04 | 159 |
| celecoxib N3 -> GLN178:OE1 | 51.6% | 2.94 | 156 |
| celecoxib N3 -> LEU338:O | 51.6% | 2.88 | 163 |
| celecoxib N3 -> SER339:O | 16.1% | 2.90 | 155 |
| PHE504:N -> celecoxib O2 | 3.2% | 3.49 | 165 |

The same frames were also counted with `gmx hbond-legacy` (distance at most
0.35 nm, angle at the donor at most 30°, all N and O atoms allowed as
acceptors) and with an independent implementation of that criterion in
`scripts/05_crosscheck_hbonds.py`. The two agreed in every frame (mean
3.00 bonds per frame, maximum difference 0); see
`results/hbond_crosscheck.json`. That criterion is looser than the one used for
the table above, which is why its mean is higher.

![Hydrogen bonds](figures/hbonds.png)

![Residues in contact with celecoxib](figures/ligand_contacts.png)

![Equilibration and production diagnostics](figures/equilibration_and_production.png)

With a single 0.3 ns trajectory these occupancies are descriptive. They show
which sulfonamide contacts were present in this run; they are not converged
estimates, and no uncertainty is attached to them.


## Limitations

- **Short and single replica.** 0.3 ns from one set of starting velocities
  cannot show convergence. RMSD and hydrogen-bond occupancies from a run this
  short are descriptive and carry no error bars; with a single trajectory I
  cannot estimate one that means anything.
- **Heme, chain B and glycans are absent.** COX-2 is a homodimer that
  binds heme. Simulating chain A alone without heme removes cofactor and
  dimer-interface contacts, which may raise the backbone RMSD and change
  the dynamics near the heme pocket and the dimer interface. In the 3LN1
  crystal structure the closest heme atom is 8.7 Å from celecoxib, so the
  omission may also affect the ligand site; this was not tested.
- **Murine protein.** 3LN1 is mouse COX-2. The results are not assumed to
  apply to human COX-2.
- **Starting pose from docking.** The ligand begins in the Vina pose, which is
  0.509 Å from the crystal pose, so stability here says little about whether the
  protocol would find the pose from scratch.
- **Fixed protonation.** Histidine states were assigned automatically and
  titratable residues were held in the states chosen at set-up.
- **Force-field accuracy.** GAFF2 with AM1-BCC charges is a general-purpose
  parameter set. The torsions of the diarylpyrazole and sulfonamide groups were
  not refitted or checked against quantum-mechanical profiles.
- **Energy conservation and an earlier run that was discarded.** Read this
  before relying on any number above.
  1. *Discarded run.* The first production run used hydrogen mass
     repartitioning (`mass-repartition-factor = 3`) with a 4 fs step, and ran for
     1.0 ns. It was **not used for any result in this repository**. It produced 141
     LINCS warnings (methyl C–H bonds rotating by more than 30° in a step), the
     `grompp` note about aromatic C–C bonds having oscillation periods short
     compared with the step, and a conserved-energy quantity that rose from
     −570,053 to −342,526 kJ/mol, a linear drift of 223,772 kJ/mol per ns
     (`results/discarded_4fs_hmr_run/summary.json`). The thermostat could not
     have compensated a drift of that size; it shows that the integration
     settings (4 fs step with repartitioned masses, LINCS order 4 with one
     iteration) did not conserve energy adequately for this system. The same
     run also has a temperature standard deviation of 27.4 K, but that is
     caused by its first saved frame (576.9 K at t = 0; 1.3 K without that
     frame), which I attribute to the hydrogen masses being changed while the
     velocities were carried over unchanged. I did not test that explanation.
     I did not investigate which of the settings is responsible. The run's log,
     the LINCS warnings, its `.mdp` file, its energy series and the summary are kept
     in `results/discarded_4fs_hmr_run/` as evidence of what happened, and
     not as results.
  2. *Check at 2 fs.* A 50 ps test from the same equilibrated state, with 2 fs steps
     and no repartitioning, gave no LINCS warnings and a conserved energy with a
     standard deviation of 259 kJ/mol (`results/two_fs_50ps_test/`). All
     reported results come from a production run with those 2 fs settings.
  3. *Residual drift in the reported run.* Even at 2 fs the conserved energy of the
     0.3 ns production run has a fitted drift of 631 kJ/mol per ns
     (standard deviation 219 kJ/mol about a mean of
     -733,066 kJ/mol). That is about 0.09% of the conserved energy per
     nanosecond, or roughly 0.009 kJ/mol per atom per ns, and the 50 ps test gave a
     similar value (656 kJ/mol per ns), so it is a small but non-zero drift. A line
     fitted to 0.3 ns of noisy data is a rough estimate. The settings
     are usable for a short run like this one, and a longer run should be monitored
     for it.
  4. *Production temperature.* In the reported run the temperature is
     300.02 ± 1.56 K (mean ± SD).
- **Early stop.** The production run was prepared for 0.5 ns and stopped at about
  303 ps because the machine had become too slow. The log in `results/logs/md.log`
  ends there.
- **No free energy.** Nothing here estimates binding affinity or selectivity.

## Running longer on your own hardware

```
conda env create -f environment.yml
conda activate cox2-md
0.3=100 ./run_all.sh          # 100 ns production; adjust to your hardware
```

`run_all.sh` runs the six stages in order. `scripts/03_run_md.sh` skips stages
that already have output and resumes an interrupted stage from its checkpoint,
so it can be restarted safely. `NTOMP` sets the number of OpenMP threads. For
independent replicas, change `gen-seed` in `mdp/nvt.mdp` and run each in its own
`WORK` directory (`WORK=/path/to/run2 ./run_all.sh`). The input structure is
downloaded from RCSB on first use.

Speed on the machine used here (8 CPU cores, no GPU) was 25.3 ns/day for NVT
and 21.3 ns/day for NPT, but only 10.6 ns/day for the 2 fs production run
(values from the GROMACS logs in `results/logs/`, which vary with the load on the
machine), so a GPU is advisable for anything beyond a few nanoseconds.

## Tests

```
python -m pytest -q tests
```

The tests cover the helper functions (RMSD, radius of gyration, hydrogen-bond
geometry, `.xvg` and `.mdp` parsing), the topology-editing script, consistency of
the `.mdp` files, the composition and charge of the ligand topology, and the
shipped results. If GROMACS is on the path, they also run `grompp` on every
`.mdp` file with celecoxib in a small water box and a 200-step minimisation.

## Repository layout

```
README.md, LICENSE, CITATION.cff
environment.yml          full environment (GROMACS, AmberTools, MDAnalysis, ...)
environment-ci.yml       reduced environment used by the CI workflow
requirements.txt         Python packages for the analysis
run_all.sh               end-to-end workflow
mdp/                     GROMACS parameter files (ions, em, nvt, npt, md)
inputs/                  Vina pose 1 (heavy atoms) and the crystal ligand from 3LN1
ligand/                  celecoxib GAFF2/AM1-BCC parameters (mol2, frcmod, itp)
scripts/                 00 inputs, 01 ligand, 02 system, 03 MD, 04 analysis, 05 H-bond cross-check,
                         06 system summary, 07 discarded-run summary; helpers
tests/                   pytest suite
results/                 tables, JSON summaries, logs, trajectory and structures (see below)
results/logs/            GROMACS logs of the executed stages
results/discarded_4fs_hmr_run/  evidence for the discarded 4 fs run (not results)
results/two_fs_50ps_test/       50 ps stability check at 2 fs
figures/                 figures shown above
```

`work/` (downloaded structure, topologies, full-system files) is created by
`run_all.sh` and is not tracked. The water-containing trajectory is not
included. `results/trajectory_protein_ligand_10ps.xtc` holds protein and
ligand for all 31 analysed frames (the fitted trajectory), and
`results/system_protein_ligand_first_frame.pdb` and `..._last_frame.pdb`
(0 and 300 ps) can serve as its topology.

## Author

Ishitta Sarkar — M.Tech in Bioinformatics (in progress, expected 2028); B.Tech Biotechnology (Honours), Dr. A.P.J. Abdul Kalam Technical University, 2022–2026

[Website](https://ishitta-sarkar.github.io) · [ORCID](https://orcid.org/0009-0008-1028-6010)

## License

MIT. See `LICENSE`.

## References

- Abraham, M. J. et al. GROMACS: high performance molecular simulations through
  multi-level parallelism from laptops to supercomputers. *SoftwareX* 1–2, 19–25
  (2015). doi:10.1016/j.softx.2015.06.001
- Lindorff-Larsen, K. et al. Improved side-chain torsion potentials for the Amber
  ff99SB protein force field. *Proteins* 78, 1950–1958 (2010).
  doi:10.1002/prot.22711
- Jorgensen, W. L. et al. Comparison of simple potential functions for simulating
  liquid water. *J. Chem. Phys.* 79, 926–935 (1983). doi:10.1063/1.445869
- Wang, J. et al. Development and testing of a general amber force field.
  *J. Comput. Chem.* 25, 1157–1174 (2004). doi:10.1002/jcc.20035
- Jakalian, A. et al. Fast, efficient generation of high-quality atomic charges.
  AM1-BCC model: II. Parameterization and validation. *J. Comput. Chem.* 23,
  1623–1641 (2002). doi:10.1002/jcc.10128
- Case, D. A. et al. AmberTools. *J. Chem. Inf. Model.* 63, 6183–6191 (2023).
  doi:10.1021/acs.jcim.3c01153
- Sousa da Silva, A. W. and Vranken, W. F. ACPYPE: AnteChamber PYthon Parser
  interfacE. *BMC Res. Notes* 5, 367 (2012). doi:10.1186/1756-0500-5-367
- Michaud-Agrawal, N. et al. MDAnalysis: a toolkit for the analysis of molecular
  dynamics simulations. *J. Comput. Chem.* 32, 2319–2327 (2011).
  doi:10.1002/jcc.21787
- Hopkins, C. W. et al. Long-time-step molecular dynamics through hydrogen mass
  repartitioning. *J. Chem. Theory Comput.* 11, 1864–1874 (2015).
  doi:10.1021/ct5010406
- Bernetti, M. and Bussi, G. Pressure control using stochastic cell rescaling.
  *J. Chem. Phys.* 153, 114107 (2020). doi:10.1063/5.0020514
- Bussi, G., Donadio, D. and Parrinello, M. Canonical sampling through velocity
  rescaling. *J. Chem. Phys.* 126, 014101 (2007). doi:10.1063/1.2408420
- Essmann, U. et al. A smooth particle mesh Ewald method. *J. Chem. Phys.* 103,
  8577–8593 (1995). doi:10.1063/1.470117
- Hess, B. et al. LINCS: a linear constraint solver for molecular simulations.
  *J. Comput. Chem.* 18, 1463–1472 (1997).
  doi:10.1002/(SICI)1096-987X(199709)18:12<1463::AID-JCC4>3.0.CO;2-H
- Wang, J. L. et al. The novel benzopyran class of selective cyclooxygenase-2
  inhibitors. Part 2: the second clinical candidate having a shorter and
  favorable human half-life. *Bioorg. Med. Chem. Lett.* 20, 7159–7163 (2010).
  doi:10.1016/j.bmcl.2010.07.054 (primary citation of PDB entry 3LN1)
- Kurumbail, R. G. et al. Structural basis for selective inhibition of
  cyclooxygenase-2 by anti-inflammatory agents. *Nature* 384, 644–648 (1996).
  doi:10.1038/384644a0
