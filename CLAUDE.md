# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

`bespoke_amber_restraints` is a collection of command-line tools for using X-ray crystallography data to iteratively optimize harmonic restraints in AMBER molecular dynamics simulations. The goal is to find the minimum restraint weights needed to keep a structure consistent with its electron density.

## Findings to know before building or analysing (November 2026)

Details and numbers: `WEIGHTS_AND_B.md` (restraint weights, B factors, map probes, 1aho chemistry),
`PRESSURE.md` (what pmemd's PRESS means here), and `bulk_solvent_bench/MD_BULK_SOLVENT_JOINT.md`: which MD
strategies agree best with the 1aho data by both sessions' measures (pipeline R and the bulk-solvent map's R-free),
and the restraint-class tests that follow from it.
- **The recommended 1aho MD**: density-weighted restraints on all protein heavy atoms plus density-picked waters,
  held without decay; CA-only (k decayed to 0.02) and uniform k 1 are the worst by both measures.
- **1aho's His64 is a C-terminal amide**, not the carboxylate `1aho.pdb` draws: each copy is one unit more positive
  than in every topology built before 2026-11-05, so the cell needs different salt (amide build: ACY x8, no NH4).
  tleap snippet: `1aho_starter_kit/his64_amide.tleap`.  The amide fits better in every test.
- **New waters take B 50**, not 999 (`leap2amber.com padwater_B`); B 999 renders as an ~8 A blob, not as nothing.
- **B may go to 0** (`optimize_weights Bfac_min`, default 0).  The GPU sfcalc (`render_engine=gpu`) renders it
  exactly; the default gemmi render does not: it sums gemmi sfcalc's `--write-map` maps, which keep gemmi's
  anti-aliasing blur, every atom + max(0, 7.43 - lowest B) A^2 at 0.965 A, rate 1.5 (2.4 at uniform B 5).  Fitting
  an overall B to Fobs absorbs it (same R), but rendered B is not the B in the file.
- **Map probes go through `check_map_sites.com`** (mapman, else `Bfac_map peek` cubic, else phenix), one value per
  atom in atom order.  Do not count `phenix.map_value_at_point` output lines (it reorders atoms within a residue),
  and do not trust its 0.5 A default grid at high resolution (27% low at 0.965 A).  Since 1ec6916 rholabel, and so
  `bulk_solvent_runme.com`'s density-derived restraint weights, read about 1.2x higher at 1aho resolution.
- Only restraints with k >= `cutoff_weight` reach the MD (409 of 2258 at the end of a 1aho weight convergence).
- **Big supercells overflow pmemd's long-range vdW correction** (32-bit products of LJ type counts once a type has
  more than 46,340 atoms): VDWAALS is wrong and the printed pressure reads high by 2 dE / V, +290 to +385 bar for
  the 6c2r 2x2x2 builds, so barometer hydration under-fills them.  `split_ljtypes.com` splits crowded types into
  exact copies; leap2amber.com and optimize_weights_runme.com apply it.  See `PRESSURE.md`.
- **Past 94 symmetry copies, one chain per copy breaks the supercell**: convert_pdb.awk's chain IDs run out of ASCII,
  continue as 2-byte UTF-8 characters (shifting every later PDB column) and then repeat, so the noalt/combine steps
  merged copies (a 4x4x6 1aho supercell, 384 copies, lost 3436 atoms).  expand2supercell_runme.com now packs whole
  copies into chains A-Z,a-z above 94 copies; every copy keeps the same residue offsets modulo the copy length.
  leap2amber.com's tleap `bond x.N.SG` lines now take N from residue order in the model (they used distang's
  renumbering, wrong for multi-chain models past 9999 residues).  `1aho_supercell_example_runme.com` builds a
  4x4x6 1aho supercell this way and runs it with a converged single-cell run's restraint weights held.

## Compiling the C Programs

Three C programs are included and must be compiled before use:

```bash
gcc -o float_add float_add.c -lm
gcc -o float_func float_func.c -lm
gcc -O3 -o Bfac_map Bfac_map.c -lm
```

These have no dependencies beyond the standard C math library.
(`Bfac_map_runme.com`, `nc2mtz_gemmi.com` and `nc2mtz_gpu.com` compile `Bfac_map`
themselves if it is missing.)

## Language and Script Conventions

- All scripts use the `.com` extension and are written in **tcsh** (`#!/bin/tcsh -f`)
- AWK programs use the `.awk` extension and are self-contained utilities
- Scripts accept `key=value` command-line arguments; the argument parsing pattern checks for an `=` sign and sets a tcsh variable matching the key name
- Configuration is read from `sourceme` files (e.g., `xtal_properties.sourceme`, `settings.sourceme`) via tcsh `source`
- Intermediate files use a `$tempfile` prefix (often `/dev/shm/${USER}/temp_<script>_$$_`) and are cleaned up on exit
- Error handling uses a `$?BAD` pattern: set `BAD = "message"` and `goto exit`; the exit label checks `$?BAD` and exits with status 9
- tcsh traps: a one-line `if ( cond ) cmd` expands every variable and performs any redirect even when cond is false
  (use if/then/endif); `$var:` followed by a space is a modifier error (write `${var}:`); ``set v = `cmd` `` collapses
  runs of spaces; tcsh reads a running script by byte offset, so never edit one in place (write a new file, `mv` it)

## Architecture

### Master Script

`optimize_weights_runme.com` is the main entry point. It:
1. Reads `xtal_properties.sourceme` and optionally `settings.sourceme` for crystal/run parameters
2. Iterates: runs AMBER MD → generates maps from structure factors → analyzes Fo-Fc difference map → adjusts restraint weights → repeat
3. Calls most other scripts in this repo as sub-steps

### Crystal Configuration (`xtal_properties.sourceme`)

This file defines the crystal system and must be created before running the master script:
```
set reso = 1.0          # resolution in Angstroms
set smallSG = P212121   # space group
set super_mult = 1,1,1  # supercell multiplier
set modulo = 64         # number of residues in one protein chain
```

### Required External Programs

- **AMBER** (18+): `pmemd.cuda_SPFP`, `cpptraj`, `tleap`, `AddToBox` — sourced from `/programs/amber22/amber.csh`
- **CCP4 Suite**: `mtzdmp`, `cad`, `mapmask`, `sfall`
- **Phenix Suite**: `phenix.refine`, `phenix.fetch_pdb`; map probing needs it only as the last resort of
  `check_map_sites.com` (mapman, `/programs/rave/lx_mapman` or `$MAPMAN`, is used first when present)
- **cpptraj 7 or later** for topology strips (`parmstrip_runme.com`, `cpptraj_strip` in the site
  `compute_settings.sourceme`): Amber22's cpptraj V6 drops every ff19SB CMAP term on a strip
- **gemmi**: for MTZ/map operations (`nc2mtz_gemmi.com`)

### Key Input Files

The master script expects these files in the working directory:
- `../refme.mtz` — structure factor MTZ file with columns FP, SIGFP, FreeR_flag
- `../centroids/centroids_in_density.pdb` — reference points in electron density
- `${template_dir}/amberme.pdb` — starting model
- `../*.mol2` and `../*.frcmod` — ligand parameter files
- `tleap_stub.in` — tleap input template

### Example driver scripts (`*_example_runme.com`) and `hurry` mode

`1aho_example_runme.com`, `6c2r_EG7_1x_example_runme.com`, and
`6c2r_EG7_2x_example_runme.com` are end-to-end drivers: fetch data → R-free flags →
ligand/salt params → HIS protonation → buildout → refmac converge → centroids/garr
→ expand to supercell → `leap2amber.com` (amber1) → the opt1/opt2… weight stages.
They are sectioned (Sections 1–14) and **each section skips if its key output
already exists**, so a killed run resumes by re-invoking the same command.  On a
stage failure the script prints `ERROR:` and exits **non-zero** (a marker is set on
normal fall-through; the `exit:` label returns 1 unless that marker is set).

Append `hurry` on the command line for a fast smoke-test: it skips buildout, refmac
convergence, garr, and the supercell refine, and takes the reference density from a
single zero-cycle `phenix.refine` of the deposit.  The start model is then just the
deposit expanded to the supercell — rough, possibly missing atoms — so hurry is only
for exercising the downstream pipeline, never production.  **Known limit:** skipping
buildout leaves long sidechains (ARG/LYS) incomplete; tleap completes them and the
rebuilt atom can stab a nearby water into a ~0-distance overlap, so the GPU MD blows
up (NaN / "illegal memory access").  buildout (which minimizes as it builds) avoids
this — a hurry run that must reach MD needs a minimization or water-declash first.

### `bulk_solvent_runme.com`: quick bulk-solvent map, no weight optimization

Standalone (does not call `optimize_weights_runme.com`): any PDB (+ mtz) → FPART/PHIPART
for the phenix_user_solvent patch or refmac.  It is the hurry path of the 1aho driver
(Sections 1, 5, 6, 8, 9, 10) plus its own hydration loop and a solvent-only map.  Sections
skip when their output exists.  Design points:
- **Restraints are fixed for the whole run**, the `align_ref.pdb` recipe: weight =
  2mFo-DFc ρ(σ) kcal/mol/Å² on protein/ligand heavy atoms with ρ ≥ 1.  Altlocs no more
  than `altloc_merge` (0.8 Å) apart are merged to their occupancy-weighted mean — the start
  position too, so start model and reference points stay one file — and every other atom
  with altlocs is unrestrained.  The weight is put in the B column of the single-conformer
  ASU model and rides through `expand2supercell_runme.com` + `reorganize_pdb_runme.com`
  (both preserve B), so `refpoints.pdb` = supercell atoms with B > 0, named exactly as
  the Amber model (no centroids_nearby matching needed).
- **Split altlocs go to different copies** (`altloc_copies=1`).  After `expand2supercell`,
  copy c of N takes, per residue, the conformer whose cumulative occupancy spans
  (c-0.5)/N (letters in one order everywhere, so residues refined with equal occupancies,
  e.g. a disulfide, keep the same letter in a copy).  `super.pdb` is each block of
  `renamed.pdb` (protein, ligands, water) copy by copy at R_c x + t_c of
  `monomer_rot_trans.txt` (mod a lattice vector), so the swap is x + R_c (x_conf -
  x_first); every atom is checked against that before anything moves, else all copies
  keep the first conformer.  Only unrestrained atoms move, so `refpoints.pdb` is unchanged.
- **Lettered waters go with their conformer** (`altloc_waters=1`, with `altloc_copies`).  A
  water residue with a single altloc letter is kept only in the copies whose conformer
  (the letter most of their split residues got, `supercell/copy_letters.txt`) is that
  letter; blank waters, and letters no copy got, stay in every copy.  Without this a
  multi-conformer ensemble (7KR0 S0112: 6 conformers, 2681 lettered + 89 shared waters)
  stacks every conformer's waters into every copy.  Copies then differ in water count,
  which is fine: waters are unrestrained and at the end of the atom list.  Pick
  `super_mult` so the copy count is a multiple of the conformer count (C2, 6
  conformers: 1,3,1 = 12 copies, 2 per conformer).
- Water is changed only at the end of the atom list, so leap2amber's `Prod.in`
  restraint groups (atom numbers) stay valid; hydrate/prod/settle inputs are edited
  copies of it.  `hydrate_runme.com` rewrites `ref.crd` itself; after
  `dehydrate_amber_runme.com` the script rebuilds `ref.crd` with
  `update_centroid_positions_runme.com`, as optimize_weights does.  (Until 2026-10-30
  `drierref.crd` was written as a cpptraj *trajectory*, which pmemd cannot read as `-ref`.)
- Hydration: under-filled cells cavitate, and the pressure then says little (1aho went
  from −2140 to −2570 bar while gaining 90 waters).  So while P < 0, steps go at least
  to `nwater_target` = (V − 1.212 Å³/Da × non-water mass)/29.9 Å³; once P > 0 only
  κ_T × `nwater_target` steps, one estimate from the cell for the whole run (the target
  must not pull a compressed cell back down).  AddToBox with
  the default 4 Å protein radius leaves a vacuum shell; hydration uses 3 Å.
- tleap charge: parse the number from either "Total unperturbed charge:" or "(…) is not
  zero", and round it — `int($7)` on the first match reads the "Total" line (printed first
  since the drivers' stubs got `charge x`) as 0, and truncates 7.999 to 7.  Fixed in the
  example drivers, example_setup_notes.com and add_salt_runme.com on 2026-10-30.
- Solvent = `WAT HOH` + salt residue names; cpptraj masks treat `+`/`-` as operators,
  so ion names go in as `Na=`/`Cl=` wildcards.
- Section 4's restraint weights come from `rholabel_runme.com`, which probes through
  `check_map_sites.com` since 1ec6916: at 1aho's 0.965 A its densities read about 1.2x
  higher than the old phenix 0.5 A probe, so the fixed restraints are stronger than in
  earlier runs.  A water-letter count that does not match the water atoms
  (`altloc_waters`) now switches off only the water filtering (660bced).

### leap2amber / tleap: connectivity and solvation gotchas

- **tleap ignores residue numbers.**  It peptide-bonds each residue's C to the
  *next residue in file order* and breaks a chain **only** at a `TER` card; it then
  merely *warns* about a long resulting bond.  A real chain break must be marked
  with TER or tleap bonds straight across the gap (a 20–130 Å "bond") and blows up.
- `ter_at_breaks.awk` inserts a TER wherever the backbone is truly broken — peptide
  C(i)–N(i+1) distance > cutoff (default 2.5 Å) or a chain-id change — keyed on
  geometry, not numbering.  `leap2amber.com` runs it on `tleapme.pdb` just before
  tleap; it is a no-op on a complete, OXT-capped model.  The post-tleap OXT guard
  compares capped C-termini to the count of TER-delimited protein segments.
- **`AddToBox` needs `-P <solute atom count>`** (atoms before the first water) so it
  masks the protein and keeps new waters `-RP` away; without it the protein is
  unmasked.  All three `add_salt_runme.com` calls (cations, anions, waters) pass it.
- `leap2amber.com` pre-sizes `padded.parm7` with `padwater` placeholder waters at
  the origin, then strips them (the last `padwater` residues) to make `xtal.prmtop`;
  the MD runs on the stripped topology.  Their B is `padwater_B` (default 50; 999 before
  2026-11-24), and every water hydration adds later inherits it.

### Script Categories

**PDB manipulation** (AWK): `convert_pdb.awk`, `filter_pdb.awk`, `reformatpdb.awk`, `sequence.awk`, `jigglepdb.awk`, `build_c2n.awk`, `build_n2c.awk`, `ter_at_breaks.awk`

**Map/MTZ handling**: `nc2mtz_runme.com`, `addup_maps_runme.com`, `addup_mtzs_runme.com`, `map_scaleB_runme.com`

**Restraint management**: `restraintlist2amber.com`, `restraintlist_update_diffmap.com`, `delete_worst_restraints.com`, `release_worst_restraints_runme.com`, `no_new_nonbonds_runme.com`

**Water/hydration**: `hydrate_runme.com`, `dehydrate_amber_runme.com`, `add_waters.com`, `water_teleport_runme.com`, `remap_waters_runme.com`

**Geometry analysis**: `distanceify_runme.com`, `centroids_nearby_runme.com`, `measure_voids_runme.com`, `molprobify_runme.com`, `quick_geo_check_runme.com`

**B factor refinement**: `Bfac_update_diffmap.com`, `map_scaleB_runme.com`, `scaleB_search_diffmap_runme.com`, `thrubond_avgB_runme.com`, `rmsd2B`, `Bfac_map`, `Bfac_map_runme.com`

### B factors as a spatial field (`Bfac.map`)

Normally B factors live per atom in `Bfac.pdb`, applied to each trajectory frame
by atom order.  `Bfac_map` keeps them as a continuous field `B(x,y,z)` in a CCP4
map instead, so B belongs to the location rather than to the atom: a water that
lands on an ordered site is immediately sharp, one that wanders off is immediately
diffuse, and nothing has to be kept in step with atom order.

```
Bfac_map build pdb=Bfac.pdb outmap=Bfac.map [sigma=0.5] [grid=0.5] [farB=999] [fardist=4.5] [sg=P1]
Bfac_map probe pdb=frame.pdb map=Bfac.map [outpdb=-] [minB=] [maxB=]
Bfac_map stats map=Bfac.map
Bfac_map update map=Bfac.map fofc=fofc_sigma.map halfrho=h [max_mod= mod_mode=] [mask=frames.pdb|- selresn=HOH]
Bfac_map peek pdb=atoms.pdb map=any.map [interp=cubic]
```
`update` refines the field by location (`optimize_weights Bfac_map=refine`), moving only the voxels the
selected atoms read in the frames (`mask=`); `peek` prints a map's value at each atom in file order with
mapman's cubic spline, and is `check_map_sites.com`'s second sampler.

- The field is `B(x) = (SUM_i w_i B_i + w0 farB) / (SUM_i w_i + w0)` with
  `w_i = exp(-r^2/2 sigma^2)` and `w0 = exp(-fardist^2/2 sigma^2)`: the local
  average of nearby atomic B, decaying to `farB` where there is no atom within
  `fardist`.
- The map holds **final** B values — `Bfac_map build` applies
  `Bscale`/`Boffset`/`minB`/`maxB`, and `probe` just interpolates. `farB` is
  never clipped by `maxB`.
- **Build the field from coordinates where every atom is real.** A production
  `Bfac.pdb` is a *B sidecar*, applied to frames by atom order — its own
  coordinates can be placeholders. In `6c2r_37C_2x/opt84/Bfac.pdb`, **400 000 of
  801 634 atoms are stacked at the origin** (100 000 padding waters × O/H1/H2/EPW),
  a spatial field cannot represent a stack of different B values at one point,
  and building from that file gave rms ΔB 12.9 Å² and **R on F 10.2%**. Building
  from the same B values on real coordinates gave rms ΔB **0.47** and R on F
  **0.60%** (401 634 atoms, P41212 2×2×2, dmin 1.9, bimodal B 2–100). So
  `Bfac_map=auto` merges the per-atom B onto a trajectory frame first and builds
  from that — which also makes the atom-order merge a once-per-stage step instead
  of once per frame. `Bfac_map build` warns when it finds stacked atoms.
- **`sigma` is the parameter that matters.** Against the per-atom path (1aho
  expanded to P1, `dmin` 1.0) R on F was 0.1% at 0.25, 0.3% at 0.35, 1.2% at 0.5,
  3.4% at 1.0, 15% at 1.5. Voxel size matters far less — 1.1% at 0.25 Å, 1.2% at
  0.5, 1.8% at 1.0, 2.4% at 1.5 — so a large supercell can use a coarse grid to
  keep the file small (4 bytes/voxel; `grid=1.0` is 8× smaller than `grid=0.5`).
  On a bimodal model (core B=8, solvent B=90) `sigma` 0.5 reproduced F to 0.01%.
- **Cost.** The 801 634-atom production supercell takes 106 s to build at
  `sigma=0.5 grid=0.5` (159 MB map, 360×360×320); probing 800 k atoms takes 1.7 s.
  Once per stage, so this is cheap next to the MD — but `grid=1.0` is 8× smaller
  and ~8× faster for ~0.5% more error on F.
- **Symmetry.** Sampling is periodic in the map's cell, so an atom several cells
  away, or one with unwrapped MD coordinates, reads the equivalent voxel by
  lattice translation (verified exact to the last printed digit for a +5a −3b +2c
  shift). Space-group symmetry is *not* applied at probe time; it is baked into
  the field by `build sg=<name>`, which deposits each atom at all of its
  symmetry-equivalent positions. Doing it at build time keeps every consumer —
  including `sfcalc_gpu_collapse` — a plain trilinear lookup, and avoids
  interpolating across an ASU boundary where the neighbouring voxels belong to a
  different symmetry copy. Building from the 1aho ASU with `sg=P212121` gives a
  field identical to one built from the same model expanded to P1 by hand (max
  difference 6e-5 Å² over 553k voxels, i.e. float32 rounding), and drops the
  fraction of the cell reading `farB` from 57% to 0.22%. Operators come from
  `$CLIBD/symop.lib` (or `symops=`/`symoplib=`); screw axes, `X-Y` forms and
  centring translations are all handled (checked on P3121 and H3).
- **Do not use `sg=` on an MD supercell.** It is already expanded and is
  deliberately not symmetric — expanding it again would average symmetry mates
  together and erase exactly the differences between subcells that the supercell
  exists to capture. `Bfac_map_runme.com` therefore defaults `sg=P1` and does
  *not* inherit `$smallSG` from `xtal_properties.sourceme`.
- **Frame pitfall.** The field must be built on the cell the coordinates live in,
  which for MD is the *supercell*. `nc2mtz` writes per-frame PDBs carrying the
  *primitive* CRYST1 with supercell coordinates, so `probe` needs
  `cell=` or `super_mult=`; both `Bfac_map` and `sfcalc_gpu_collapse` refuse to
  sample when the two frames disagree rather than silently reading wrong voxels.
- Wiring: `Bfac_map=<file>` or `Bfac_map=auto` on `nc2mtz_gemmi.com`,
  `nc2mtz_gpu.com` and `optimize_weights_runme.com`. Empty (default) = per-atom
  path, unchanged. `auto` builds the field into the temp dir from whatever
  per-atom B the old path would have used; pass a file name to keep a field
  across iterations.
- On the GPU path the sampling happens inside `sfcalc_gpu_collapse`
  (`bfacmap=`), so no per-atom sidecar is written at all. On the gemmi path the
  field is sampled into each frame's B column, because `gemmi sfcalc` only takes
  per-atom B — that path exists as the reference implementation.

**Supercell/symmetry**: `expand2supercell_runme.com`, `xsame_runme.com`, `hsame_runme.com`, `wrap_into_cell.com`, `superxform.com`

### `float_add` and `float_func`

Low-level utilities for operating on raw binary float files (including CCP4 electron density maps). They compute statistics (mean, RMS, skewness, kurtosis, CC) and can scale/offset/combine float files. Useful for direct map arithmetic outside of CCP4 tools.

## Demo Systems and Starter Kits

Two crystal systems are used for development and demonstration:

### 1aho — scorpion toxin (reference demo)
64 residues, P212121, 0.965 Å resolution, super_mult=1,1,1 (single unit cell).
No protein ligand; salt = NH4 + ACY at 0.68 M.  All data is public (PDB deposit).
His64 is C-terminally amidated (UniProt P01484), although `1aho.pdb` draws a carboxylate:
see `WEIGHTS_AND_B.md` and `1aho_starter_kit/his64_amide.tleap`.  Crystallized at pH 6.8.
MTZ labels are already FP/SIGFP/FreeR_flag — no cad renaming needed.

Starter kit: `1aho_starter_kit/` in this repo.
Tarball also available: `https://bl831.als.lbl.gov/~jamesh/amber/1aho/example_starter4.tgz`
See `1aho_starter_kit/CLAUDE.md` for full details.

### 6c2r — Aurora Kinase A (production system)
272 residues, P41212, two datasets:
  - AMPPNP (2.4 Å, ligand LIG/AMPPNP, salt NH4+SO4) — projects 6c2r_AMPPNP and 6c2r_LIG
  - EG7 compound (1.9 Å, ligand EG7, salt NH4+SO4) — project 6c2r_37C_2x

Both use super_mult=2,2,2; data from Dirk's private models; badlinks=1 required
(phenix creates a spurious Lys-LIG covalent bond that crashes Amber).

Starter kit: `6c2r_AMPPNP/claude/starter_kit/` in the project directory.
See that kit's `CLAUDE.md` and `PROTOCOL.txt` for full details.

## Example Workflow

See `example_setup_notes.com` for a complete walkthrough starting from a PDB ID,
downloading data, preparing AMBER topology, and running the optimization loop.
The 1aho system in `1aho_starter_kit/` is the recommended starting point.
