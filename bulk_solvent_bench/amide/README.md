# 1aho His / C-terminus / salt test scripts (2026-11-24 to 29)

Copies of the scripts in the author's `$AMBER_WORK/amide/` that `WEIGHTS_AND_B.md` and
`../MD_BULK_SOLVENT_JOINT.md` cite. They expect that tree's layout (`$AMBER_WORK/1aho_hurry_test`, `run_local.csh`, the
Amber and CCP4 installs; see the bulk_solvent_bench settings in `compute_settings.sourceme.template`) and are kept as
the record of how each run was built, launched and scored, not as portable tools.

| script | what |
|---|---|
| `launch_restraint_classes.sh` | the five restraint-class arms `ff19_opc_rc_*` |
| `setup_his_builds.sh`, `build_his.csh` | the no-salt His tautomer builds `build_2s2r_amide_h*` (source of the s68 builds' protonation and tleap stubs) |
| `salt068_base.csh` | the shared 0.68 M ammonium acetate placement (11 NH4 + 15 ACY per cell) |
| `setup_s68_builds.sh`, `build_s68.csh` | the six charge-test builds `build_s68_{cEE,EE,ED,DD,MD,PD}` |
| `launch_s68_tests.sh` | the charge-test runs `ff19_opc_s68_{cEE,EE,ED,PD}` |
| `setup_s68_flip.sh` | `build_s68_PDp`: PD with His54's ring relabelled to the P orientation (positive control) |
| `launch_s68_controls.sh` | launches runs given as name:build (the controls `ff19_opc_s68_{PDp,DD,PD_r2,ED_r2}` by default) |
| `setup_s68_more.sh` | `build_s68_{PE,DE,ME}`: the rest of His54 {HIE, HID, HIP, mix} x His64 {HIE, HID} |
| `setup_s68_samesalt.sh` | `build_s68_{QD,MD,PD,PE}_u`: His54 HIP in 1, 2 or 4 copies at the SAME salt as DD (charge left to PME's uniform background); `build_s68_{DE,DD}_n`: NH4+ on crystal water HOH51 at His64 ND1 |
| `salt_base.csh`, `setup_salt_series.sh`, `add_counter_acy.py` | salt series: ammonium acetate at 0.17 / 0.34 / 1.36 M, builds `build_s{017,034,136}_{DD,DE}` |
| `worst_restraints.py` | per-atom restraint energy w d^2 and weight over iterations, pooled over copies; waters by nearest protein atom |
| `nh4_site.py` | NH4+ and nearest water distance to His64 ND1 / Tyr42 O per copy per iteration (`amber_N.rst7`); output `nh4_site_s68_n.txt` |
| `release_stats.py` | which restraints the release step seeds and resets, per run |
| `his_neighbours_md.py` | partners within 3.2 A of the His ring N over a run's saved frames |
| `his_check.py` | His54/His64 labels, ring H and charges per copy in a build's `xtal.prmtop` |
| `his_chi.py` | His chi1/chi2 (ring orientation) in PDB files |
| `his_chi_nc.py` | His chi1/chi2 over a run's saved `amber_N.nc` |
| `his_fofc.py` | iteration-averaged Fo-Fc at the His ring atoms and ring-H sites, and the local ring Fo-Fc rms (ccp4-python) |
| `gpu_nc2mtz_test.csh`, `cmp_render.py`, `avg_frames.py` | the gemmi vs GPU render comparison (`WEIGHTS_AND_B.md`, 2026-11-25) |
| `worst_restraints_final13_101-199.txt`, `nh4_site_final_{DD,DE}_n.txt` | final scoring of the same-salt, NH4+ and salt-series runs (itr 101-199) |
| `his64_copy.py` | His64 NE2/CE1/OXT/O and Cys12/Cys63 SG/CB restraint energy per copy, grouped by each run's alt-A / alt-B disulfide copies; outputs `his64_copy_101-198.txt`, `his64_copy_mix_101-199.txt` |
| `setup_s68_mix64.sh` | His64 tautomer mixtures tied to the disulfide conformer (`DX`, `DY`) and graft swaps (`DDsw`, `DEsw`, `DDb13`, `DEb13`), and the Latin square `LS1`-`LS4` (each pose has all four conformer x tautomer states) |
| `setup_s68_hip64.sh` | His+64 arms (`DP_u`, `DZ_u`, `DZr_u`), with the CHIP C-terminal amide stub (+1) |
| `setup_s68_his1130.sh` | partial His+54 with HIE64 (`QE_u`, `ME_u`) and NH4+ on the His64 NE2 side (`DD_n27`, `DE_n27`) |
| `place_acy58.py` | acetate on crystal water HOH58 between His64 ND1 and Arg62 NH2 (arm `DD_a58`), orientation by clash scan |
| `queue_hip64.sh` | starts launch_s68_controls.sh arms as slots free, holding this session's concurrent runs at <= 7 GPUs |
| `launch_Bcont.sh` | per-atom B continuations of s68_DD / s68_DE from itr 200 (`_pB`; `_pBg` with the GPU render) |
| `launch_Bref.sh` | `Bfac_restrained` arms (`DD_Bfr`, `DD_B0`, `DD_Bp5`), alternative reference maps (`DD_rA`, `DD_rFo`, `DD_r2F`) a control (`DD_c`), and the free-set-removed reference (`DD_rZ`, `DD_BfrZ`), all from s68_DD itr 200 |
| `refmaps/make_refs.py` | the alternative references from the alt48 (msander 48-copy, phenix) refinement: 2mFo-DFc, Fo at PHIc, unweighted 2Fo-Fc |
| `refmaps/make_nofree.py` | the run reference with the test set (flag 0) set missing (`ref_orig_nofree.mtz`) |
| `refmaps/fobs_R.py` | R-work / R-free of a run's MD Fcalc (`avg_N.mtz`) against Fobs, per iteration and for the window's ensemble average; outputs `fobsR_*.txt` |
| `challenge/challenge_rank.py` | most-challenged runs (sum w d^2 per iteration) with Amber restraint energy, and the most-challenged atoms; outputs `rank_*.txt`, `atoms_*.txt` |
| `challenge/charged_salt.py` | challenge on charged groups (Arg, Lys, Asp, Glu, N-terminus) vs salt |
| `wsettle/` | do the weights settle: active count, churn and drift (`wsettle.py`), release cycles (`wcycle.py`, `wswitch.py`, `wshape.py`, `wref.py`, `weff.py`, `wlag.py`), releases late in runs (`rel_end.py`, `rel_pB.py`) |
| `avg_window_R.sh`, `fc_R.py`, `avgwin/` | R of averaging windows and Fcalc-block R between quarters of a run (convergence) |
| `protrender/` | protein-only vs full-system re-render of s68_DD iterations (`render.sh`, `render_B.sh` at a set uniform B) |
