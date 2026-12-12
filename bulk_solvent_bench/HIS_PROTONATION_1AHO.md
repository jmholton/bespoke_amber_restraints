# His protonation in 1aho: best guess as of 2026-12-11

Two lines of evidence, each with its own blind spots:

- **X-ray** (the refinement session, 25 Nov): H omit maps and add-H controls on two refined models (bxfield gb3 and
  best_so_far), plus a His54 ring-flip test. This evidence sees the H directly but is noisy: one H is 2-3 null sd.
- **MD** (this session, 25-27 Nov): 16 restrained ff19SB/OPC runs of the P212121 cell (4 copies), crystallisation salt
  0.68 M ammonium acetate, every His54 × His64 combination, most in duplicate; 13 more runs (27-28 Nov: replicate,
  same-salt controls, NH4+ at His64 ND1, salt series), results below. This sees the H only indirectly:
  through how far each atom (and nearby waters) must be pulled to stay in its density. It depends on the force field
  and solvent model.

## Best guess

| | ring orientation | C-terminus | tautomer | confidence |
|---|---|---|---|---|
| **His54** | M (χ2 about −100°) | – | **HD1 present; HE2 0.3-1** (HID / His⁺; the value depends on the bulk-solvent model) | orientation firm; HD1 firm; HE2 model-dependent |
| **His64** | one orientation (χ2 about +60°) | **amide** | **HID**: HD1 1.01 ± 0.35, HE2 −0.05 ± 0.42 (occupancy scans, 2026-12-10) | amide firm; HID about 3σ in the best model, contested by MD |

For MD the best single choice is **HID54 / HID64 (`DD`)**. It keeps every firm X-ray result: HD1 on both His, no
HE2 on His64, M ring. It drops only the weakest one, His54 HE2 at 1.2 null sd. It also avoids the one large MD
penalty, the strain of a fully charged His54. Its weak point is His64, where MD prefers HIE (below). `DD` now has a
replicate (`DD_r2`).

**New since 27 Nov (final, itr 101-199):** an NH4+ placed on crystal water HOH51 stays H-bonded to His64 ND1 only
when ND1 carries no H (HIE64; 2-3 copies of 4); with HID64 it is pushed away at once. But in MD the NH4+ fits the
density worse than water (+20 whole-cell, +0.7 point R), so MD does not support NH4+ there. The same-salt controls
confirm that His54 strain comes from its charge, not the counter-acetates, and HIE64 beats HID64 at every salt
concentration (0.17-1.36 M). Best guess unchanged; the X-ray HD1 peak still decides His64 (analysis 3 below).

**New since 1 Dec (final; details in the last MD section below):** about 50 more runs, under six restraint schemes
(deposited refpoints with three weight rules, 22-altloc refpoints, best.pdb partner refpoints) and with ions placed at
both His64 nitrogens. In every scheme HID64 carries 1.5-5 times the His64 NE2 strain of HIE64 (1.2-2.1 vs 0.0-1.25,
summed over the 4 copies), and ensemble R-free never separates the tautomers (gaps 0.000-0.006, below the 0.008-0.010
spread between replicates). Where the alt-B copies get their own His64 partner refpoints (phenix split or best.pdb
A/B), HIE64 strain goes to zero (0.00-0.05) and HID64 strain does not (1.98). Neither cation (NH4+ at HOH27, facing NE2) nor anion (acetate at
HOH58, facing ND1) rescues HID64: the one good NH4+ run did not replicate. Charging His54 in 1-2 copies does not
help with HIE64 either. So the conflict stands: MD consistently wants an H on His64 NE2, the X-ray says it is absent.
For MD the better default is `DE` (HID54 / HIE64); the crystal best guess stays HID64 until the refinement-side tests
(analyses 2-3) are done.

**New since 9 Dec (refinement-side tests, 2026-12-10; section "Refinement-side H tests" below):** occupancy scans in the
best model (R-free 0.103) put His64 HD1 at 1.01 ± 0.35 and HE2 at −0.05 ± 0.42, so **His64 is HID** at about 3σ;
HIE64 is 2.5-2.9σ off on each H. His54 HE2 scans to 0.95 ± 0.32 in that model but about 0.3 in the flat-mask
deposited model; the frozen bulk-solvent part holds −2.3 H at that site, more than the signal, so His54 HE2 stays
open. The H between His64 ND1 and HOH51 fits neither water+HID nor NH4+ + HIE cleanly. R-free does not separate any
of it (0.1026-0.1029). So the X-ray now says HID64 directly, and MD still prefers HIE64.

## His54

**Ring orientation: M, firm.**
- The X-ray ring N/C swap test wants every P-orientation altloc relabelled. It does so by 15-24 noise sd in every H
  treatment. M sits at the baseline [measured].
- best_so_far's 8 χ2 > 0 altlocs (occupancy 0.42) are mislabelled; it is one ring, not a flip mixture [inferred].
- Every MD build started in M.
  - It stayed in M in every copy of every run, except one: copy 3 of the carboxylate control `cEE` flipped to P for
    86 % of frames (itr 101-199).
  - `PDp` was built in P on purpose and stayed there.

**HD1: present, firm.**
- In the refined omit maps (one orientation, M) HD1 reads +1.2 of an H.
- Every arm without HD1 leaves it as +0.9 of an H of residual.
- gb3 agrees: +1.0 at 3.1 null sd [measured].

**HE2: partial, weak.**
- X-ray:
  - In the M refined omit, HE2 reads +0.59 ± 0.50 [measured].
  - The HID arm leaves +0.94 at HE2 [measured].
  - The HIP arm leaves both N-H at −0.3 / −0.2, within one null sd [measured].
  - So X-ray ranks His⁺ first, but cannot separate full from partial HE2 [inferred].
- MD: a fully charged His54 does not sit where the density puts it [measured].
  - Restraint energy w·d² per copy at the ring's outer edge, itr 101-199:

    | His54 in the run | NE2 | CE1 |
    |---|---|---|
    | HIP in all copies (`PD`, `PD_r2`, `PDp`, `PE`, `PE_r2`) | 0.33-0.46 | 0.26-0.36 |
    | mixed: HIP in copies 1+3, HID in 2+4 (`MD`, `ME`, two runs each) | 0.18-0.23 | 0.15-0.18 |
    | HIE or HID (8 runs) | 0.00-0.13 | 0.00-0.10 |

  - The strain scales with the number of charged copies.
  - The weights at those atoms rise from about 0.05 to 1-2 (the density insists).
  - The charged ring draws more water: 1.5 vs 1.0 waters within 3.2 Å of NE2, and 0.5 vs 0.2 at CE1. Acetate touches
    it in under 4 % of frames.
  - The `PDp` control (wrong ring labels, same charge) shows the same strain, so it comes from the charge, not the
    labels.
- Pipeline R also groups by His54 charge [measured].
  - Values: neutral His54 32.98-33.32 %, mixed 33.50-33.86 %, all HIP 33.71-33.99 %. Replicates agree within 0.17.
  - But it is confounded: each HIP copy adds a counter-acetate (19 → 21 → 23 per cell), so this is not clean evidence.
- An early MD-render Fo-Fc look (itr 101-199, four arms) agrees: His54 ring rms 1.52 for HIP vs 1.17-1.36 for
  HIE [measured].

**Reading [inferred].**
- HD1 is certain. HE2 is at most partial: the X-ray wants some, and MD rejects a full charge on every copy.
- A His near its pKa in the crystallisation buffer, mostly HID with a minority His⁺, fits both. The 1aho entry gives
  crystallisation pH 6.8 (REMARK 280 / `_exptl_crystal_grow.pH`; no precipitant recorded) and data at 287 K. At pH 6.8 a
  His of pKa about 6.5 is about one third His⁺ [inferred]. The papers give 0.2 M ammonium acetate, but the crystals
  were grown by evaporation, so the final salt was higher (JH, 2026-11-29); the example's 0.68 M
  (`1aho_example_runme.com` `salt_conc`) is a plausible guess for it.
- Partners: in the 1aho model a water sits 2.81 Å from ND1. It also bridges to Gln37 OE1 of a neighbouring copy
  (copy 4, residue 229). This suits ND1-H donating to it [inferred].
- NE2 has a water at 3.20 Å, which is nearer to Leu29 O (2.88 Å).
- Nothing in the structure demands a charge.

## His64 (C-terminus)

**C-terminal amide: firm.**
- UniProt P01484 lists His64 as amidated.
- In MD the carboxylate is the worst model of the C-terminal junction:
  - His64 O carries 0.37 as the carboxylate vs 0.00-0.07 in all 15 amide runs.
  - Thr57 O and three nearby waters behave the same way.
  - Lys2 NZ improves only partly (0.49 → 0.24-0.44).

**Tautomer: HID by X-ray, HIE by MD.** This is the open conflict.

- X-ray [measured]:
  - HE2 is absent in every test of both models: refined omit +0.13 / +0.25.
  - A modelled HE2 leaves −0.74 to −1.22, about 2.6 null sd below zero.
  - HD1 is present at 0.58 (gb3) to about 1.0 (best_so_far).
  - The carry-forward refinement `bsfflip_Mmix` has His54 M HIP and His64 HID. Its His residuals are all flat.
- MD [measured], energy per copy over itr 101-199:

  | runs | His64 NE2 | water about 2.9 Å from His64 ND1 | whole cell |
  |---|---|---|---|
  | HIE64 (`DE`, `PE`, `ME` ×2 each, `EE`, `cEE`) | 0.16-0.31 | 0.01-0.05, 0.15 in `PE_r2`, absent in 2 runs | 127-139 (`cEE` 151) |
  | HID64 with HIE54 (`ED` ×2) | 0.29-0.32 | 0.15-0.30 | 137, 148 |
  | HID64 with HD1 on His54 (`DD`, `PD` ×2, `PDp`, `MD` ×2) | 0.45-0.56 | 0.17-0.23 | 135-150 |

  - With HID64 the His64 ring edge (NE2, CE1) is strained.
  - A water restraint that repick placed about 2.9 Å from ND1 is also strained. It carries weight 6-8, and is not one of
    the two crystal waters.
  - The His64 strain is worst when His54 also carries HD1, a cross-talk whose cause is open. It is not a rotamer change:
    His64 stays χ1 trans and χ2 +56 to +73° in every frame. Nor is it a ring-label assignment.
  - The `DD` replicate repeats it only partly: His64 NE2 0.30 in `DD_r2` vs 0.52 in `DD` (itr 101-199). The
    cross-talk is within run-to-run scatter; HID64 strain itself (0.30-0.62 in all 11 HID64 runs vs 0.15-0.31 HIE64)
    is not.
  - `DE` (HID54 / HIE64) has the lowest whole-cell pair, 127 and 129.
  - Replicates scatter by up to 11, so the totals only lean.

**Reading [inferred].**
- The X-ray result is direct and replicated across two models and every arm. The MD result is indirect, and the
  energies involved (0.2-0.3 per copy) are below the strongest restraints in every run (0.4-0.6, at Arg62 CZ, Arg18
  NH1, Asp8 OD2, Lys58 O).
- So HID64 stands as the best guess.
- The MD dissent most likely points at the solvent around ND1, not at the tautomer itself:
  - Crystal HOH51 sits 3.04 Å from ND1. It is 2.79 Å from Tyr42 O and has two water neighbours: four tetrahedral
    partners.
  - That is equally consistent with a water accepting from ND1-H (HID) or with an NH4+ donating to an unprotonated ND1
    (HIE). Crystals grew from ammonium acetate, and NH4+ is isoelectronic with water.
  - The second crystal water, HOH58 (3.12 Å from ND1, 3.04 Å from Arg62 NH2), is not a cation site next to an Arg. It is
    4.15 Å from HOH51, so the pair is not an acetate.
  - best_so_far has partial waters (occupancy 0.10-0.11) 1.93 and 2.39 Å from ND1. That is too close for an H-bonded
    water, but about where the H of a donor to ND1 would sit.
- A partial HD1 (0.58 in gb3) would fit a minority of His64 with an NH4+ on ND1 instead of an H.
- **MD test of NH4+ at HOH51 (itr 0-199)** [measured]: NH4+ replaced HOH51 in all 4 copies.
  - With HIE64 (`DE_n`) NH4+ holds 2.8-3.0 Å from ND1 and 2.7-2.9 Å from Tyr42 O. Over itr 101-199 it is within
    3.3 Å of ND1 in 92 %, 63 % and 27 % of iterations in copies 1, 3 and 4 (copy 4 hovers at about 4 Å). Copy 2
    left at itr ~30 and stays 14 Å away.
  - With HID64 (`DD_n`) NH4+ starts already pushed to 4.0 Å from ND1 after equilibration, keeps Tyr42 O briefly, and
    is 5-7 Å away by itr 20. A water takes the ND1 site at about 2.9 Å.
  - So an NH4+ at this site requires an unprotonated ND1 [measured, in MD]. The X-ray "HD1" peak would then be the
    NH4+ H, about 2.0 Å from ND1, not 0.86 Å [inferred].
  - Cost over itr 101-199: `DE_n` 147 whole-cell vs `DE` 127; `DD_n` 151 vs `DD` 143-147. In `DE_n` the His64
    C-terminal O and amide N (OXT) carry 0.22 / 0.38 per copy vs 0.00 / 0.19 in `DE`; pipeline R 33.77 vs 33.07 %.
    NH4+ on this site in MD fits the density worse than water.
- Chloride at full occupancy on these sites is unlikely. Cl⁻ has nearly twice water's electrons, and HOH51/HOH58 rank
  only 17th and 21st of 121 waters by density. Partial chloride is not excluded.

## What R-free and pipeline R say

- Refinement R-free cannot see the ring N-H: all H arms lie within 0.0005 [measured].
- Pipeline R in MD moves about 0.6 points with His54's charge, but that is confounded by the counter-acetates.
- Neither decides the tautomers; the difference density and the restraints do.

## New MD tests: final results (itr 101-199; runs launched 2026-11-27 18:50, finished 2026-11-28)

All runs use the same settings as above; run directories are `1aho_hurry_test/ff19_opc_<name>`. Scored over itr
101-199 like the 16 earlier runs (`amide/worst_restraints_final13_101-199.txt`). Replicates scatter by about 0.2 per
copy at His64 NE2 (`DD` 0.52, `DD_r2` 0.30) and by up to 11 whole-cell; pipeline R by about 0.1 point.

The runs:
- **Replicate:** `s68_DD_r2`, a second run of the best-guess arm.
- **Same-salt controls** (`amide/setup_s68_samesalt.sh`). Every arm gets DD's salt unchanged (11 NH4 / 19 ACY). Extra
  His54 charge is left to PME's uniform neutralizing background, not countered with acetates. This removes the acetate
  confound in the HIP comparisons. Arms: `s68_QD_u` (HIP54 in 1 copy of 4, HID64; net +1), `s68_MD_u` (HIP54 in 2 of
  4; +2), `s68_PD_u` (HIP54 in all, HID64; +4), `s68_PE_u` (HIP54 in all, HIE64; +4).
- **NH4+ at His64 ND1:** crystal water HOH51 replaced by NH4+ in all 4 copies (the 4 NH4+ farthest from protein were
  moved, so the salt is unchanged). `s68_DE_n` is HIE64; `s68_DD_n` (HID64, NH4+ facing an N-H) is the control.
  Results are under His64 above.
- **Salt series** (`amide/setup_salt_series.sh`) on `DD` and `DE`: `s017_*` 0.17 M (2 NH4 / 10 ACY), `s034_*` 0.34 M
  (5 / 13), `s136_*` 1.36 M (23 / 31), beside the 0.68 M runs (11 / 19).

**Same salt vs acetate-countered** (energy per copy; whole cell per iteration; pipeline R to data in %):

| | `DD` / `DD_r2` | `DE` | `QD_u` | `MD` | `MD_u` | `PD` | `PD_u` | `PE` | `PE_u` |
|---|---|---|---|---|---|---|---|---|---|
| His54 in 4 copies | 0 HIP | 0 | 1 | 2 | 2 | 4 | 4 | 4 | 4 |
| His54 NE2 | 0.03 / 0.02 | 0.04 | 0.12 | 0.20 | 0.19 | 0.46 | 0.27 | 0.33 | 0.25 |
| His64 NE2 | 0.52 / 0.30 | 0.19 | 0.42 | 0.45 | 0.41 | 0.51 | 0.62 | 0.25 | 0.31 |
| whole cell | 143 / 147 | 127 | 134 | 146 | 136 | 135 | 141 | 136 | 126 |
| R % | 33.30 / 33.22 | 33.07 | 33.50 | 33.50 | 33.30 | 33.99 | 33.79 | 33.74 | 33.69 |

- His54 NE2 strain rises with the number of charged His54 without any extra acetate: 0.02-0.04 neutral, 0.12 with
  1 of 4, 0.19 with 2 of 4, 0.25-0.27 with all 4. The acetates add to it (`PD` 0.46 vs `PD_u` 0.27) but most of it is
  the charge [measured].
- Pipeline R keeps the charge ordering without the acetate confound: same salt, neutral 33.07-33.30 %, all-HIP
  33.69-33.79 % [measured].
- A minority His⁺54 (`QD_u`) costs little: His54 NE2 0.12, whole cell 134, between `DE` and `DD`. Consistent with
  "mostly HID".
- Whole-cell totals do not rank the arms: the spread is within replicate scatter except `DE`/`PE_u` (126-127) against
  `DD_r2`/`MD` (146-147).

**NH4+ at HOH51** (`amide/nh4_site_final_{DE,DD}_n.txt`): fraction of itr 101-199 with NH4+ N within 3.3 Å of His64 ND1,
per copy:

| | copy 1 | copy 2 | copy 3 | copy 4 | whole cell | R % | His64 O / OXT |
|---|---|---|---|---|---|---|---|
| `DE_n` (HIE64) | 0.92 (mean 3.0 Å) | 0.00 (14 Å, left at itr ~30) | 0.63 (3.4 Å) | 0.27 (4.0 Å) | 147 vs `DE` 127 | 33.77 vs 33.07 | 0.22 / 0.38 vs 0.00 / 0.19 |
| `DD_n` (HID64) | 0.00 (12 Å) | 0.00 (8 Å) | 0.00 (14 Å) | 0.00 (11 Å) | 151 vs `DD` 143-147 | 34.10 vs 33.22-33.30 | 0.11 / 0.27 vs 0.02 / 0.18-0.28 |

- With HIE64 the NH4+ holds the site in 2-3 copies of 4 for 50 ns; with HID64 it never does [measured].
- But in MD the NH4+ fits the density worse than the water it replaced: +20 whole-cell, +0.7 point R, and strain at
  the His64 C-terminal O and amide N [measured]. The MD gives no positive support for NH4+ there; it says only that if
  an NH4+ is there, ND1 has no H.

**Salt series** (whole cell; His64 NE2 / His54 NE2 per copy; R %):

| salt | `DD` | `DE` |
|---|---|---|
| 0.17 M | 141; 0.43 / 0.00; 32.90 | 124; 0.26 / 0.04; 32.71 |
| 0.34 M | 132; 0.43 / 0.00; 32.84 | 133; 0.19 / 0.06; 33.06 |
| 0.68 M | 143 / 147; 0.52 / 0.30; 0.03 / 0.02; 33.30 / 33.22 | 127; 0.19 / 0.04; 33.07 |
| 1.36 M | 142; 0.43 / 0.15; 33.96 | 135; 0.21 / 0.12; 33.76 |

- HIE64 gives the lower His64 NE2 strain at every salt concentration (0.19-0.26 vs 0.30-0.52) [measured].
- 1.36 M is too much salt: R 0.5-0.9 point worse than every lower concentration, and His54 NE2 strained even when
  neutral (0.12-0.15) [measured].
- 0.17-0.34 M fit about as well as 0.68 M or slightly better (R 32.71-33.06 % vs 33.07-33.30 %); the difference is
  near replicate scatter. Lys2 NZ stays at 0.23-0.34 throughout.

## His64 strain follows the Cys12/Cys63 disulfide conformer (2026-11-28)

Every MD build grafts the deposit's alt-B Cys12/Cys63 (relaxed disulfide) into copies 3+4; copies 1+2 keep alt A.
Split by copy (`amide/his64_copy.py`, `amide/his64_copy_101-198.txt`, itr 101-198), His64 NE2 strain is higher in the
alt-B copies in all 29 runs [measured]:

| His64 in the run | alt-A copies (1+2) | alt-B copies (3+4) | Cys63 CB, A / B |
|---|---|---|---|
| HIE64 (13 runs) | 0.00-0.18 (median about 0.04) | 0.29-0.61 (about 0.35) | 0.00 / 0.01-0.49 |
| HID64 (16 runs) | 0.13-0.55 (about 0.3) | 0.34-0.73 (about 0.65) | 0.00 / 0.04-0.54 |

- HIE64 lowers His64 strain by about 0.3 per copy in both conformers. With alt A and HIE64 the His64 ring is nearly
  free of strain; this is the cleanest MD tautomer signal, and it is not caused by the altloc.
- The alt-B copies carry about 0.3 extra at His64 whatever the tautomer, plus strain at Cys63 CB (zero in alt A). The
  alt-B disulfide and the His64 C-terminus next to it do not both fit their density in MD [measured]. Something in the
  real alt-B molecules (a His64 position or protonation that goes with alt B, not in the model) is unaccounted for
  [inferred].
- Caveat: alt B and copy index are confounded here (always copies 3+4). The swapped-graft runs below separate them.

New runs (launched 2026-11-28 20:14, b5sd1, 200 itr; `amide/setup_s68_mix64.sh`):
- `s68_DX`: HID54; His64 HIE in alt-A copies, HID in alt-B copies.
- `s68_DY`: HID54; His64 HID in alt-A copies, HIE in alt-B copies.
- `s68_DDsw`, `s68_DEsw`: `DD` and `DE` with the alt-B graft in copies 1+2 instead of 3+4.
- `s68_DDb13`, `s68_DEb13` (launched 20:23): alt B in copies 1+3, alt A in 2+4, breaking both the copy index and the
  copy pairing.
- Per-atom B continuations `s68_DD_pB`, `s68_DE_pB` (`amide/launch_Bcont.sh`): forked at itr 200, B per atom from
  5.00, multiplicative steps up to 2x, floor 0, no smoothing, releases still on, to itr 300. Question: does letting
  an atom's B drop stop its weight running to the cap (disulfide SG release seeds)?

## Mixture and swapped-graft runs: final results (itr 101-199 and 175-199; 2026-11-29)

His64 NE2 restraint energy per copy, averaged over each run's copies in that disulfide conformer
(`amide/his64_copy.py`, now graft-aware; `amide/his64_copy_mix_101-199.txt`, itr 101-199) [measured]:

| run | alt-B copies | His64 in A / B copies | NE2, A copies | NE2, B copies | Cys12 SG, A / B |
|---|---|---|---|---|---|
| `DE` | 3+4 | HIE / HIE | 0.02 | 0.35 | 0.18 / 0.01 |
| `DEsw` | 1+2 | HIE / HIE | 0.05 | 0.36 | 0.21 / 0.00 |
| `DEb13` | 1+3 | HIE / HIE | 0.05 | 0.52 | 0.15 / 0.00 |
| `DD` | 3+4 | HID / HID | 0.36 | 0.69 | 0.14 / 0.03 |
| `DDsw` | 1+2 | HID / HID | 0.57 | 0.52 | 0.13 / 0.00 |
| `DDb13` | 1+3 | HID / HID | 0.18 | 0.52 | 0.19 / 0.01 |
| `DX` | 3+4 | HIE / HID | 0.01 | 0.65 | 0.12 / 0.02 |
| `DY` | 3+4 | HID / HIE | 0.30 | 0.28 | 0.16 / 0.01 |

- The extra His64 strain follows the alt-B disulfide wherever it is grafted, not the copy index or copy pairing, in
  7 of 8 runs; the exception is `DDsw` (HID64 everywhere), where alt-A copies are as strained (0.57 / 0.52). The
  copies trade strain: alt-A copies strain Cys12 SG instead (0.12-0.21, against 0.00-0.03 in alt B) [measured].
- HIE64 is better than HID64 in both conformers (A about 0.04 vs 0.2-0.6; B 0.35-0.52 vs 0.52-0.69). Tying HID64
  to alt B (`DX`) is the worst His64 placement in the alt-B copies; `DY` is flat at about 0.3 in both. No tested
  tautomer-per-conformer mixture beats HIE64 everywhere [measured]. The residual alt-B strain points at the alt-B
  disulfide or its graft rather than at protonation [inferred].
- Whole-run challenge (itr 175-199; `amide/challenge/rank_mixfinal.txt`): `DE` 118, `DDb13` 128, `DEsw` 131,
  `DDsw` 134, `DX` 134, `DEb13` 139, `DD` 144, `DY` 148. Three HIE64-everywhere runs that differ only in where alt B
  is grafted already span 118-139, so whole-run totals do not separate the arms.
- R against Fobs (`amide/refmaps/fobs_R.py`, ensemble of itr 175-199, R-work / R-free as fractions): `DE` 0.244 /
  0.235, `DX` 0.241 / 0.234, `DY` 0.243 / 0.236, the sw/b13 runs 0.243-0.246 / 0.238-0.242, `DD` 0.249 / 0.248. Spread
  between same-chemistry runs about 0.008 in R-free.

## Both tautomers in one pose, and His+64 (2026-11-30)

**Latin square** (`s68_LS1`-`LS4`, `amide/setup_s68_mix64.sh`, launched 2026-11-29 17:51; user: "Would surprise me if
both Cys12 altlocs had exactly the same protonation over the whole pose"). Every pose carries all four (disulfide
conformer, His64 tautomer) states, one per copy, and each copy index takes each state once across the four runs.
His64 NE2 energy per state, itr 101-199 (`amide/his64_copy_LS_hip_101-199.txt`) [measured]:

| state | LS1 | LS2 | LS3 | LS4 | mean | homogeneous run (`DE` / `DD`) |
|---|---|---|---|---|---|---|
| alt A, HIE64 | 0.00 | 0.04 | 0.03 | 0.00 | **0.02** | 0.02 |
| alt A, HID64 | 0.19 | 0.19 | 0.17 | 0.19 | 0.18 | 0.36 |
| alt B, HIE64 | 0.16 | 0.39 | 0.46 | 0.09 | **0.28** | 0.35 |
| alt B, HID64 | 0.64 | 0.34 | 0.82 | 0.62 | 0.60 | 0.69 |

- The two effects add: alt B costs about +0.26 (HIE) to +0.42 (HID), HID about +0.17 (alt A) to +0.33 (alt B),
  independent of copy index and of what the other copies carry. HIE64 is the better tautomer in each conformer even
  when the pose holds both [measured].
- Mixing does not lower the whole-run cost: challenge (itr 175-199) LS 134-148 vs `DE` 118 and `DD` 144; ensemble
  R against Fobs, R-free 0.233-0.240 vs `DE` 0.235 and `DD` 0.248 (fractions).

**His+64** (`amide/setup_s68_hip64.sh`; same salt, charge to the PME background; C-terminal amide CHIP stub, +1):
`DZ_u` HIE in alt A / His+ in alt B (to itr 199), `DP_u` His+ everywhere and `DZr_u` His+ in alt A / HIE in alt B (to
itr 160 so far). His64 NE2, itr 101-157 (`amide/his64_copy_hip_101-157.txt`) [measured]:

| state | `DE` | `DZ_u` | `DP_u` | `DZr_u` |
|---|---|---|---|---|
| alt A | HIE 0.01 | HIE 0.00 | His+ 0.13 | His+ 0.38 |
| alt B | HIE 0.41 | His+ 0.49 | His+ 0.58 | HIE 0.36 |

- His+ does not relieve the alt-B strain; it costs about as much as HID there. His+ in alt A costs 0.13-0.38 vs HIE
  0.01 [measured].
- Ensemble R-free vs Fobs, itr 133-157: `DE` 0.236, `DZ_u` 0.237, `DZr_u` 0.241, `DD` 0.244, `DP_u` 0.252.
  Challenge: `DE` 129, `PE_u` 131, `PD_u` 132, `DZ_u` 134, `DZr_u` 137, `DP_u` 141, `DD` 141.
- Cys12 SG strain stays in the alt-A copies (0.10-0.20) whatever His64 carries; alt-B SG is about 0.

So in MD, HIE64 is best in every combination tried, and the alt-B extra strain (about 0.25-0.3 at His64) is not a
protonation effect. X-ray still reads HID64 (HE2 absent). Every flipped-ring state puts an H (HE1) on the deposited
NE2 direction too, so a ring flip cannot reconcile the two [inferred].

**Launched 2026-11-30 from 13:54** (`amide/setup_s68_his1130.sh`; results in the next section):
- `QE_u`, `ME_u`: His+54 in 1 or 2 of 4 copies (pH 6.8 partial charge) with HIE64. QD_u / MD_u did this with HID64.
- `DD_n27`: HID64 with NH4+ on crystal water HOH27, 3.03 A from His64 NE2. An NH4+ there can donate to the
  unprotonated NE2 of HID64, the X-ray state; `DE_n27` (HIE64, NH4+ facing NE2-H) is the control. The earlier
  `DD_n`/`DE_n` placed NH4+ on the ND1 side.
- `DD_a58` (launched 16:20): HID64 with an acetate on crystal water HOH58, which sits 3.12 A from His64 ND1 and
  3.04 A from Arg62 NH2. A carboxylate there can accept from ND1-H (the X-ray HID state) and pair with Arg62, whose
  CZ is among the most-challenged atoms. One acetate O on the site, the rest oriented by a clash scan
  (`amide/place_acy58.py`); the 4 acetates farthest from protein moved, salt unchanged, net 0.


## Ions, His⁺54, partner refpoints and weight rules: final results (2026-12-01 to 12-09)

Measures as before: His64 NE2 restraint energy (w·d²) per copy, itr 101-199 (`amide/his64_copy.py`; tables
`amide/his64_copy_1201_scratch_101-199.txt`, `his64_copy_rf_101-199.txt`, `his64_copy_rt_101-199.txt`), and ensemble
R against Fobs, itr 175-199, as fractions (`amide/refmaps/fobs_R.py`; `fobsR_1201.txt`, `fobsR_multi.txt`,
`fobsR_rt_175-199.txt`, `fobsR_rf_175-199.txt`, `fobsR_rf3_175-199.txt`). "Sum" is NE2 over the 4 copies; "A / B" is
the mean over the alt-A and alt-B copies. Replicate pairs differ by up to 0.010 in R-free and up to 0.9 in the sum.

**1. Ions at the His64 nitrogens do not rescue HID64** [measured].

| run | change from `DD` (HID54 / HID64) | NE2 A / B | sum | R-free |
|---|---|---|---|---|
| `DD` / `DD_r2` | – | 0.36 / 0.69, 0.27 / 0.34 | 2.10 / 1.21 | 0.248 / 0.240 |
| `DD_n27` / `DD_n27_r2` | NH4+ on HOH27 (3.03 Å from NE2) | 0.22 / 0.66, 0.38 / 0.49 | 1.75 / 1.75 | 0.231 / 0.241 |
| `DD_a58` | acetate on HOH58 (3.12 Å from ND1, 3.04 Å from Arg62 NH2) | 0.07 / 1.04 | 2.20 | 0.242 |
| `DD_a58o` | the same, acetate restrained to its own placed points | 0.77 / 0.95 | 3.44 | 0.241 |
| `DD_n27a58o` | both ions | 0.94 / 0.45 | 2.77 | 0.245 |
| `DE_n27` (HIE64 control) | NH4+ on HOH27, facing NE2-H | 0.00 / 0.43 | 0.86 | 0.234 |
| `DE` / `DE_r2` (HIE64) | – | 0.02 / 0.35, 0.01 / 0.61 | 0.75 / 1.25 | 0.2345 / 0.2347 |

- `DD_n27`'s R-free 0.231 (best of its round) was luck: the replicate scores 0.241, and neither run lowers the
  His64 strain below `DD`'s range.
- The acetate's apparent relief of the alt-A copies in `DD_a58` (0.07) came with its methyl restrained to water
  sites; once the acetate had its own points (`DD_a58o`) the His64 strain came back (0.77) and R did not move.

**2. A partial charge on His54 does not help with HIE64 either** [measured]. `QE_u` (His⁺54 in 1 copy of 4) R-free
0.240, sum 0.90; `ME_u` (2 of 4) 0.243, sum 0.69; against `DE` 0.2345. Keep His54 neutral in MD.

**3. His⁺64** (final, itr 175-199) [measured]: `DZr_u` (His⁺ in alt A) 0.236, `DZ_u` (His⁺ in alt B) 0.239,
`DP_u` (His⁺ everywhere) 0.243; sums 1.49 / 1.20 / 1.32. Not ruled out by R, but never better than HIE64, and in the
alt-A copies His⁺ costs 0.10-0.40 against HIE's 0.00-0.02.

**4. Alt-B partner refpoints remove the alt-B strain only for HIE64** [measured]. The deposited model has no alt-B
position for His64 or Asn11; refining 1aho with them split puts His64 B 0.55 Å from A along the direction the MD
pulls (phenix.refine split test, 2026-12-01: R-free 0.1575 vs 0.1580, so R cannot confirm it). Given partner points:

| run | refpoints | NE2 A / B | sum | R-free |
|---|---|---|---|---|
| `DE_hb` (HIE64) | deposited + phenix His64/Asn11 alt B | 0.00 / 0.00 | 0.00 | 0.238 |
| `DE_best` / `DE_best_r2` (HIE64) | best.pdb, all A/B | 0.00 / 0.01, 0.01 / 0.02 | 0.03 / 0.05 | 0.247 / 0.245 |
| `DD_n27_best` (HID64 + NH4+) | best.pdb, all A/B | 0.56 / 0.43 | 1.98 | 0.249 |
| `DE_bestBBAA` (HIE64) | best.pdb, one letter per copy | 0.29 / 0.14 | 0.85 | 0.235 |
| `DD_n27_bestBBAA` (HID64 + NH4+) | best.pdb, one letter per copy | 0.40 / 0.38 | 1.55 | 0.230 |

- With partners available, HIE64 is strain-free in every copy; HID64 stays at 0.4-0.6 per copy in both conformers.
  This is the cleanest form of the MD preference: the alt-B confound is gone and HID64 is still strained.
- R does not follow the strain: the all-A/B best.pdb refpoints cost about 1 point of R-free whatever the tautomer
  (attributed to repick hopping between dense refpoints, not to His64).

**5. The preference survives every restraint scheme** [measured]. Same builds, four tautomer arms (`DE`, `DD`, `EE`,
`ED`), mean His64 NE2 sum and mean R-free per scheme:

| scheme | HIE64 runs: NE2 sum | HIE64 R-free | HID64 runs: NE2 sum | HID64 R-free |
|---|---|---|---|---|
| deposited refpoints, original weight rule (`DE`, `DE_r2`, `EE` / `DD`, `DD_r2`, `ED`) | 0.99 (0.75-1.25) | 0.2352 | 1.53 (1.21-2.10) | 0.2407 |
| reltol 0.5, σ ratio (`*_rt5`, `DE_rt4`) | 0.80 (0.68-1.10) | 0.2352 | 1.69 (1.35-1.91) | 0.2316 |
| reltol 0.2, fraction (`*_rf2`) | 0.80 (0.55-1.17) | 0.2342 | 1.61 (1.24-1.98) | 0.2346 |
| reltol 0.3, fraction (`*_rf3`, run 2026-12-07/08) | 0.73 (0.49-0.96) | 0.2259 | 1.79 (1.57-1.94) | 0.2286 |
| 22-altloc refpoints (`*_multi`) | 0.33 (0.14-0.57) | 0.2549 | 1.57 (1.22-1.78) | 0.2566 |

- HID64 costs 0.5-1.2 more per cell than HIE64 in every scheme, about 0.15-0.3 per copy.
- R-free favours HIE64 in four schemes and HID64 in one, by 0.000-0.006: within replicate scatter every time.
- The weight-rule changes (reltol) lowered R-free by about 0.01 overall (rf3 grid 0.2273 vs control grid 0.2379)
  without changing the tautomer contrast.
- His⁺54 with HID64 on 22-altloc refpoints (`PD_multi`) is the most strained His64 of all (3.77).

**Reading [inferred].**
- The MD signal for HIE64 is consistent, replicated and independent of restraint scheme, refpoint set, salt and
  nearby ions. It is small (w·d² 0.15-0.3 per copy, below the strongest restraints in every run) and R cannot
  see it.
- The X-ray signal for HID64 is direct but rests on one H at 0.96 Å.
- Things that could reconcile them, none tested yet: a ff19SB/OPC bias at this His (the ring sits against the
  C-terminal amide and Tyr49 OH), a water or cation network around NE2 that MD does not reproduce, or an H that is
  present but disordered (refinement-side analysis 2). Analysis 3 below (which side of ND1/HOH51 holds the H) and a
  His64 HE2 occupancy scan are the decisive refinement tests.
- Practical: use HID54 / HIE64 (`DE`) for MD of 1aho; report HID64 as the crystallographic best guess with the MD
  dissent noted.

## Refinement-side H tests (2026-12-10)

`/home2/jamesh/projects/his_tautomer_2026-12-10/` (`summary.txt`; `mkarms.py`, `hfit.py`; method from the 25 Nov
`his_omit.py`). Each arm is refined with phenix 2.2, and difference density is then fitted at each H site with H
templates. Fractions are in units of one H.

- **bsf:** the 25 Nov best_so_far carry-forward (`bsfflip_Mmix_001.pdb`).
  - 16 altlocs; His54 M ring His⁺; His64 HID with the 105.2° NE2 edits.
  - Frozen Fpart solvent; R 0.081 / 0.103.
  - Unit 0.326 (MnoH refined omit).
- **dep:** deposited 1AHO.
  - Single conformer; 129 full waters; HID54 / HID64.
  - Flat mask; R 0.154 / 0.165.
  - Unit 0.458 (amide median).

The original analysis plan and its outcomes:

1. **His54 HE2 occupancy.**
   - In bsf, with the M ring and HD1 full, the residual crosses zero at **f = 0.95 ± 0.32**. The fit is linear: rms
     misfit 0.03, slope −1.49.
   - In dep (flat mask), HE2 is about 0.3: +0.25 in the omit and −0.75 when modelled at full.
   - The two disagree. In bsf the frozen solvent part already holds −2.3 H at HE2, which is larger than the +1.4
     signal, so the bsf value is conditional on that solvent model.
   - HD1 is unambiguous in both families. In the dep omit it is +3.6, with a best B multiplier of 1.5.
2. **His64 HD1 and HE2.** In bsf both scans are linear (rms misfit 0.02):
   - **HD1 crosses zero at f = 1.01 ± 0.35**, with HE2 absent;
   - **HE2 crosses zero at f = −0.05 ± 0.42**, with HD1 full.

   So His64 is HID. HIE would need HD1 0 and HE2 1, which are 2.9σ and 2.5σ away. The solvent part at these sites is
   −1.2 (HD1) and −0.9 (HE2), smaller than the signal.

   dep cannot make this call. Its omit shows HD1 +1.7 and HE2 +2.2, and with both modelled it still leaves +0.9 and +1.1:
   a floor from the single conformer, not H content.

   B profiles of the omitted HD1 favour a large B (m 6) in bsf and m 2 in dep. "Partial versus mobile" is therefore not
   settled, but the scans give full occupancy.
3. **His64 ND1 / HOH51.**
   - Templates were fitted jointly: HD1; an H 0.89 Å from the HOH51 water toward ND1; H's toward Tyr42 O, Cys63 O,
     HOH124 and HOH119; plus local nulls.
   - The two pictures predict different (HD1, H toward ND1) pairs: water + HID gives (1, 0); NH4⁺ + HIE gives (0, 1).
   - The data give about (1, 0.8). With HD1 omitted: bsf +0.94 / +0.77, `bsf_w1_omit` +1.07 / +0.96. With HD1 modelled
     (bsf base) the pair is −0.43 / +0.81.
   - O–ND1 is short in bsf (2.66 Å), and the two sites are only about 0.9 Å apart on one line. The joint fit probably
     splits one peak, so neither picture is confirmed.
   - The H's toward Cys63 O and HOH124 come out negative (−1.1 to −2.1), so the extra two NH4⁺ H's are not seen.
   - The `bsf_w1_hd1` arm went unstable (water B 64, +11 at the H toward ND1); disregard it.
4. **Chloride.**
   - Twelve strong water sites refined as Cl⁻ reach occupancy 0.39-0.58: about a water's worth of electrons, so no
     evidence for Cl⁻.
   - The HOH58 site is flat with either a water or a half Cl⁻ (−0.0 to −0.3 map sd).
   - With nothing modelled at HOH58, the flat-mask arms show +8.8 map sd there, so something is there and a water
     fits it.
5. **Ring angles refined free.** The ND1 − NE2 angle difference (protonated N about 109°, unprotonated about 105°):

   | | His64 | His54 |
   |---|---|---|
   | bsf, restraints relaxed | +0.5 ± 0.8° | +0.6° |
   | dep, restraints relaxed | +0.8° | +1.7° |
   | HID-restrained | +1.5° | – |
   | HIE-restrained | −0.2° | – |

   The free values lean slightly toward HID but are not decisive. The Trp38 NE1 control stays at 108.9-109.1°.

**R-free** is flat across all tautomer arms: 0.1026-0.1029 in bsf and 0.1646-0.1661 in dep. A single half-occupancy
water at HOH51 (`bsf_w1_omit`, occupancy 0.48) gives 0.1016.

**Reading.**
- **His64 HID** is now a direct X-ray result at about 3σ in the best model. The bulk-solvent bias at His64 is smaller
  than the signal.
- **His54 HE2** remains open and depends on the solvent model, somewhere between 0.3 and 1. It needs a scan with the
  solvent part re-fitted (or a flat mask) on the multi-conformer model.
- **For MD,** HID64 is the crystal answer. MD strains it more than HIE64 (1.2-2.1 vs 0.0-1.25), which under the
  minimal-restraint goal is a cost to be measured rather than a vote for HIE.
  - The weight_scaledown runs give a first look. At weight_scaledown 0.99, itr 300, DD_rf3 (HID64) holds map CC 0.921
    with about 1080 active restraints, against about 1185 for DE_rf3 (HIE64).
  - DD started lower (1154 vs 1286 at itr 200), so this is suggestive only.
- His⁺54 has been run in MD only as a strain test, not under weight_scaledown.

## Sources

- **X-ray:** refinement session report of 2026-11-25 (`his_omit.py`; `his_omit_gb3.txt`, `his_omit_bsf*.txt`,
  `flip_{P,M,X}*.txt`, `flip_Mmix.txt`; bl831 `maperror_protmodel_2026-11-25/bsfhis`, `bsfflip`). Null sd is in units
  of one H after refinement.
- **MD runs:** `/scratch/jamesh/projects/amber/1aho_hurry_test/ff19_opc_s68_<arm>`.
  - All runs: b5sd1 settings, code_391d233, `min_align_weight=0`, uniform B 5, 200 itr, scored over itr 101-199.
  - Builds: `amide/setup_s68_builds.sh`, `setup_s68_flip.sh`, `setup_s68_more.sh`, `setup_s68_samesalt.sh`,
    `setup_salt_series.sh`.
- **MD measures** (in `/scratch/jamesh/projects/amber/amide/`, mirrored in bespoke_amber_restraints
  `bulk_solvent_bench/amide/`):
  - `worst_restraints.py`; tables `worst_restraints_s68_16arms_101-199.txt`, `worst_restraints_final13_101-199.txt`
    (`worst_restraints_interim_101-121.txt` superseded);
  - `nh4_site.py` (NH4+ and water distances to His64 ND1 / Tyr42 O per iteration); tables
    `nh4_site_final_DE_n.txt`, `nh4_site_final_DD_n.txt` (itr 101-199), `nh4_site_s68_n.txt` (interim);
  - `his_chi_nc.py`, `his_neighbours_md.py`, `release_stats.py`, `his_fofc.py`.
- **Runs since 2026-12-01:** ion, His⁺ and best.pdb runs in `/scratch/jamesh/projects/amber/1aho_hurry_test` (read
  only since 2026-12-07); `*_rf2`, `*_rf3` and later in `/home2/jamesh/projects/amber/1aho_hurry_test`. Setup:
  `amide/setup_s68_his1130.sh`, `place_acy58.py`, `queue_1201.sh`, `queue_1202c.sh`, `queue_1207.sh`.
- **Refinement-side H tests (2026-12-10):** `/home2/jamesh/projects/his_tautomer_2026-12-10/summary.txt`, `rfree.txt`,
  `fits/`; start models and settings `starts/`, `mkarms.py`; fitting `hfit.py`, `collect.py`.
- **Joint doc:** `MD_BULK_SOLVENT_JOINT.md` has the run-by-run detail.
