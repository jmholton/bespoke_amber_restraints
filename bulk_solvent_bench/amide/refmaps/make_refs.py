#!/usr/bin/env python3
"""Alternative reference maps for the restraint-weight Fo-Fc (2026-11-29; user: "consider switching reference map to be
that of lowest-Rfree-yet run that bulk solvent survey session found. another experiment is to use Fo@PHIc or unweighted
2Fo-Fc map as reference").  Source: phenix refinement of the msander 48-copy ensemble (alt48_001, R-work 0.0599,
R-free 0.0940; MSANDER_48COPY_BEST.md).  Output columns Fref PHIref (what optimize_weights expects), P212121:
  ref_alt48_2mFoDFc.mtz   2FOFCWT / PH2FOFCWT as phenix wrote it (sigmaA-weighted, missing filled with DFc)
  ref_alt48_FoPHIc.mtz    F-obs-filtered at PHIF-model; observed work reflections only (free set left out)
  ref_alt48_2FoFc.mtz     2|Fo| - |Fmodel| at PHIF-model (Fmodel already on the Fobs scale incl. bulk solvent); a
                          negative amplitude flips the phase by 180; observed work reflections only
usage: ccp4-python make_refs.py   (writes into this directory)"""
import os, numpy as np, gemmi
# settings (environment variables; see compute_settings.sourceme.template):
AMBER_WORK = os.environ.get("AMBER_WORK") or os.getcwd()
src = AMBER_WORK + '/ensemble_select/pca/refine/alt48/alt48_001.mtz'
out = os.path.dirname(os.path.abspath(__file__))
m = gemmi.read_mtz_file(src)
hkl = np.array(m.make_miller_array())
col = lambda l: np.array(m.column_with_label(l), float)
free = col('R-free-flags'); fo = col('F-obs-filtered'); fm = col('F-model'); pm = col('PHIF-model')
f2 = col('2FOFCWT'); p2 = col('PH2FOFCWT'); f2n = col('2FOFCWT_no_fill')
obs = ~np.isnan(fo)
# CCP4 flags 0-19; alt48_001.eff: test_flag_value = 0
tv = 0
isfree = free == tv
print('reflections %d, observed %d, free %d (flag %g)' % (len(hkl), obs.sum(), (isfree & obs).sum(), tv))
print('2FOFCWT_no_fill present at free reflections: %d of %d' % ((~np.isnan(f2n) & isfree).sum(), (isfree & obs).sum()))
def write(name, F, P, keep, note):
    mt = gemmi.Mtz(with_base=True); mt.spacegroup = m.spacegroup; mt.cell = m.cell
    mt.add_dataset('ref'); mt.add_column('Fref', 'F'); mt.add_column('PHIref', 'P')
    k = keep & ~np.isnan(F) & ~np.isnan(P)
    neg = F < 0; F = np.abs(F); P = np.where(neg, P + 180, P); P = np.where(np.isnan(P), P, P % 360)
    data = np.column_stack([hkl[k], F[k], P[k]]).astype(np.float32)
    mt.set_data(data); mt.history = [note]; mt.write_to_file(os.path.join(out, name))
    print('%-24s %6d reflections, %d flipped, mean F %.1f' % (name, k.sum(), (neg & k).sum(), F[k].mean()))
write('ref_alt48_2mFoDFc.mtz', f2, p2, np.ones(len(hkl), bool), 'alt48_001 2FOFCWT PH2FOFCWT')
write('ref_alt48_FoPHIc.mtz', fo, pm, obs & ~isfree, 'alt48_001 F-obs-filtered at PHIF-model, work set')
write('ref_alt48_2FoFc.mtz', 2 * fo - fm, pm, obs & ~isfree, 'alt48_001 2Fo-Fmodel at PHIF-model, work set')
