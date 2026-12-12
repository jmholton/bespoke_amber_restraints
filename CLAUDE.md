# CLAUDE.md - bespoke_amber_restraints

Guidance for Claude Code (or any assistant) working in a clone of this repository.

## What this is

Command-line tools that use X-ray data to tune harmonic positional restraints in AMBER MD of a
crystal (unit cell or supercell). The loop is: run restrained MD -> compute structure factors
and maps from the trajectory -> compare with the observed data (Fo-Fc) -> adjust each atom's
restraint weight -> repeat. The aim is the weakest set of restraints that keeps the MD
ensemble consistent with the electron density. A side tool, `bulk_solvent_runme.com`, makes
an explicit-solvent bulk-solvent map (FPART/PHIPART) without any weight optimisation.

`README.md` is the user manual (prerequisites, parameter reference, script reference,
troubleshooting). Read it before changing behaviour. `WEIGHTS_AND_B.md` and `PRESSURE.md`
hold background analyses; they mention the author's own run directories, which will not
exist on your machine.

## Layout (flat; everything lives at the top level)

- `optimize_weights_runme.com` - the master loop. Resumes from its own restart files; stop it
  cleanly by creating a file named `exit` in the run directory.
- `leap2amber.com` - tleap topology build plus min/cool/heat/equilibration stages.
- `*_example_runme.com` - end-to-end drivers (`1aho_...` is the public reference demo; the
  `6c2r_...` drivers need a starting model that is not distributed here).
  `example_setup_notes.com` is the annotated walkthrough the README Quick Start follows.
- Other `*_runme.com` / `*.com` - single steps (maps, restraints, waters, supercell, B factors).
- `*.awk` - self-contained PDB manipulation utilities.
- `float_add.c`, `float_func.c`, `Bfac_map.c` - C utilities (see Build). Docs in `docs/`.
- `run_report.py`, `itr_timing.py` - read-only monitors of running/finished runs.
- `1aho_starter_kit/` - PDB 1aho model, MTZ, salt ligand parameters, HIS states and
  `xtal_properties.sourceme` for the demo.
- `bulk_solvent_bench/` - research scripts and results behind the bulk-solvent work. Not part
  of the pipeline; many contain hard-coded paths from the author's machines. Do not treat
  them as reusable tools without checking.

## Dependencies (found on PATH / standard environment variables)

- **AMBER** (README says 18+, the example drivers say 22+): `pmemd.cuda_SPFP`,
  `pmemd.cuda_DPFP`, `sander`, `tleap`, `cpptraj`, `AddToBox`; `$AMBERHOME` set by `amber.csh`.
  A CUDA GPU is strongly recommended; without one set `pmemd` to `pmemd.MPI` or `sander`.
  Topology strips need **cpptraj V7.00.0 or later** (older cpptraj silently drops ff19SB CMAP
  terms when stripping); otherwise ParmEd is used, slower.
- **CCP4** (`$CCP4`, `$CLIBD`, `$CCP4_SCR`): `mtzdump`, `cad`, `mapmask`, `sfall`, `sftools`, `reindex`, ...
- **Phenix** (`$PHENIX`): `phenix.refine`, `phenix.fetch_pdb`, `phenix.cif_as_mtz`, ...
- **gemmi** (command line and Python module) for MTZ/map work; the default map renderer.
- **Python 3** with numpy (some scripts also gemmi, scipy, or cctbx via `phenix.python`).
- Optional: gnuplot (plots), mapman (`$MAPMAN`, else on PATH; fastest map sampler),
  SLURM (`srun`, `sinfo`).
- Optional GPU structure factors (`render_engine=gpu`, `nc2mtz_gpu.com`) need a
  `sfcalc_gpu_collapse` binary that is **not in this repository**; pass
  `sfcalc_gpu=/path/to/sfcalc_gpu_collapse`. It needs CUDA compute capability 7.0+.
- On SBGrid systems packages are under `/programs`; the settings template only falls back to
  those paths when `AMBERHOME` / `PHENIX` / `CCP4` are not already set.

## Build

```
gcc -o float_add float_add.c -lm
gcc -o float_func float_func.c -lm
gcc -O3 -o Bfac_map Bfac_map.c -lm
```
Standard C maths library only. `Bfac_map_runme.com`, `nc2mtz_gemmi.com` and `nc2mtz_gpu.com`
compile `Bfac_map` themselves if it is missing. Put the repo directory on `PATH`.

## Settings: three sourceme files, all optional, all tcsh

- `compute_settings.sourceme` - **how this site runs jobs**: program setup lines, the MD
  commands `pmemd` / `pmemin` / `sander`, `cpptraj_strip`, and SLURM prefixes `sruncpu` /
  `srungpu`. Copy `compute_settings.sourceme.template` and edit. Without it every job runs on
  the local machine with the programs already in your environment (MD on the local GPU).
  SLURM is used only if you set a prefix here. Read from the **current directory**, so symlink
  it into each run directory (the example drivers do this).
- `xtal_properties.sourceme` - the crystal: `reso`, `smallSG`, `smallCELL`, `nsymops`,
  `super_mult` (e.g. `2,2,2`), `modulo` (residues per chain), `ligands`, `salt`, `salt_conc`.
  `optimize_weights_runme.com` falls back to built-in 1aho values (and asks for confirmation)
  if it is missing.
- `settings.sourceme` - `optimize_weights_runme.com` run parameters only; **re-read at the
  start of every iteration**, so it is how you tune a running job.
- Any variable can also be given on the command line as `key=value`; the parsing loop sets the
  tcsh variable of the same name if it already exists.
- Scratch/temp: scripts default to `/dev/shm/$USER/...` for temp files, and
  `optimize_weights_runme.com` tries a list of per-user scratch directories (ending with
  `/dev/shm/$USER` and `/tmp/$USER`) until one is writable. Some scripts accept `tempfile=` to override; others
  hard-code the prefix, so check the script before relying on it.

## Running a minimal example

Make a fresh working directory, copy in `1aho_starter_kit/` contents (or let the driver fetch
1aho from the PDB) and run `1aho_example_runme.com` from there. It is sectioned; **each
section skips if its key output exists**, so re-running after a crash resumes. On failure it
prints `ERROR:` and exits non-zero. Append `hurry` for a fast smoke test that skips model
building and refinement and uses the deposited model directly. Hurry is only for exercising
the pipeline: incomplete side chains completed by tleap can clash with waters and make GPU MD
fail (NaN / illegal memory access) unless you minimise or declash first.

Monitor runs with `run_report.py RUNDIR` (stdlib only) and
`run_report.py rfactor RUNDIR --fobs data.mtz` (needs gemmi + numpy).

## Tests

There is no automated test suite. The practical check is the 1aho demo (with `hurry` for
speed), watching `run_report.py` output and R factors. `Bfac_map_runme.com` reports how well a
B-factor field reproduces the per-atom B that built it.

## Conventions

- `.com` files are **tcsh** (`#!/bin/tcsh -f`). Errors: `set BAD = "message"; goto exit`; the
  `exit:` label prints it and exits non-zero. Temp files share a `$tempfile` prefix and are
  removed at exit.
- tcsh traps: a one-line `if ( cond ) cmd` still expands variables and performs redirects when
  cond is false (use if/then/endif); `$var:` followed by a space is a modifier error (write
  `${var}:`); ``set v = `cmd` `` collapses runs of spaces; tcsh reads a running script by byte
  offset, so never edit a running script in place (write a new file and `mv` it).
- Restraint weights are kcal/mol/A^2; B factors in A^2; maps are CCP4 format; MTZ input needs
  `FP`, `SIGFP`, `FreeR_flag` (rename with `cad` if yours differ).

## Gotchas worth knowing before editing

- **tleap ignores residue numbers**: it bonds each residue to the next in file order and breaks
  a chain only at `TER`. `ter_at_breaks.awk` inserts TER at real geometric breaks;
  `leap2amber.com` runs it before tleap.
- **`AddToBox` needs `-P <solute atom count>`** or it does not mask the protein.
- **Parse the tleap net charge robustly**: take the number from either "Total unperturbed
  charge" or "... is not zero" and round it; truncating 7.999 gives 7.
- **cpptraj masks treat `+`/`-` as operators**: give ion names as `Na=` / `Cl=` wildcards.
- **Water must stay at the end of the atom list**: restraint groups are atom numbers, so only
  append/remove waters there.
- **Large supercells overflow pmemd's long-range vdW correction** (32-bit products once one
  LJ type has more than 46,340 atoms), making VDWAALS and the printed pressure wrong.
  `split_ljtypes.com` splits crowded types into identical copies; leap2amber and
  optimize_weights apply it. See `PRESSURE.md` for what pmemd's PRESS means with restraints.
- **More than 94 symmetry copies**: one chain ID per copy runs out of printable ASCII and
  corrupts PDB columns. `expand2supercell_runme.com` packs copies into chains A-Z,a-z instead.
- **Map probing goes through `check_map_sites.com`** (mapman, else `Bfac_map peek`, else
  phenix), one value per atom in atom order. Do not count lines of
  `phenix.map_value_at_point` output (it reorders atoms within a residue).
- **Rendered B is not file B on the gemmi path**: gemmi's sfcalc maps carry an anti-aliasing
  blur; the GPU renderer does not. A fitted overall B absorbs it.
- **`Bfac_map` fields**: build from coordinates where every atom is real (padding waters
  stacked at the origin ruin the field); `sigma` matters far more than grid spacing; never
  use `sg=` on an MD supercell (it would average the copies the supercell exists to keep
  distinct); `nc2mtz` frame PDBs carry the primitive CRYST1 with supercell coordinates, so
  pass `cell=` or `super_mult=` when probing.
- Only restraints with weight >= `cutoff_weight` reach the MD.
