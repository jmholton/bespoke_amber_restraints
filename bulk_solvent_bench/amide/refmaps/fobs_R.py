#!/usr/bin/env python3
"""R-work / R-free of MD Fcalc against Fobs, independent of the run's reference map (2026-11-29).  The pipeline R in
fofc_Rplot.txt is R against reference.mtz (2mFo-DFc amplitudes), so it changes meaning when the reference changes.
Fobs = F-obs-filtered of alt48_001.mtz (1aho, P212121, 0.965 A), free set = flag 0 (5.2%).
Fcalc = FCavg/PHICavg of avg_N.mtz: every frame rendered by gemmi sfcalc in P212121 with the primitive cell, so the 4
copies (protein + explicit solvent) are symmetry-superposed onto one ASU and averaged; no bulk-solvent model.
Scale: k * exp(-(B11 h^2 a*^2 + B22 k^2 b*^2 + B33 l^2 c*^2)/4), fitted on the work set (log least squares, then k
refined on sum Fo*Fc / sum Fc^2).  Reported as fractions.
  itr  = mean over single iterations (one 0.5 ns ensemble each)
  avg  = the phased mean of all iterations in the window, scored once (a longer ensemble)
usage: fobs_R.py first last rundir ...   (iterations missing in a run are skipped)"""
import sys, os, numpy as np, gemmi
# settings (environment variables; see compute_settings.sourceme.template):
AMBER_WORK = os.environ.get("AMBER_WORK") or os.getcwd()
SRC = AMBER_WORK + '/ensemble_select/pca/refine/alt48/alt48_001.mtz'
m = gemmi.read_mtz_file(SRC); h = np.array(m.make_miller_array())
fo = np.array(m.column_with_label('F-obs-filtered'), float); fl = np.array(m.column_with_label('R-free-flags'), float)
ok = ~np.isnan(fo); obs = {tuple(x): i for i, x in enumerate(h[ok])}; fo = fo[ok]; free = fl[ok] == 0
a, b, c = m.cell.reciprocal().a, m.cell.reciprocal().b, m.cell.reciprocal().c
H = h[ok].astype(float); S = np.column_stack([(H[:, 0] * a) ** 2, (H[:, 1] * b) ** 2, (H[:, 2] * c) ** 2]) / 4
def score(F):
    fc = np.abs(F); w = ~free & (fc > 0) & (fo > 0)
    A = np.column_stack([np.ones(w.sum()), -S[w]]); x = np.linalg.lstsq(A, np.log(fo[w] / fc[w]), rcond=None)[0]
    g = np.exp(-S @ x[1:]) * fc; k = np.sum(fo[w] * g[w]) / np.sum(g[w] ** 2); g *= k
    R = lambda s: np.sum(np.abs(fo[s] - g[s])) / np.sum(fo[s])
    return R(~free), R(free)
def load(D, i):
    f = os.path.join(D, 'avg_%d.mtz' % i)
    if not os.path.exists(f): return None
    t = gemmi.read_mtz_file(f); hh = np.array(t.make_miller_array())
    F = np.array(t.column_with_label('FCavg'), float) * np.exp(1j * np.radians(np.array(t.column_with_label('PHICavg'), float)))
    out = np.zeros(len(fo), complex)
    for j, x in enumerate(map(tuple, hh)):
        if x in obs: out[obs[x]] = F[j]
    return out
i0, i1 = int(sys.argv[1]), int(sys.argv[2])
print('%-18s %-9s %4s  %-15s  %-15s' % ('run', 'itr', 'n', 'itr Rw / Rf', 'avg Rw / Rf'))
for D in sys.argv[3:]:
    Fs = [F for F in (load(D, i) for i in range(i0, i1 + 1)) if F is not None]
    if not Fs: continue
    r = np.array([score(F) for F in Fs]); ra = score(np.mean(Fs, axis=0))
    print('%-18s %-9s %4d  %.4f / %.4f  %.4f / %.4f' % (os.path.basename(D.rstrip('/')).replace('ff19_opc_', ''),
          '%d-%d' % (i0, i1), len(Fs), r[:, 0].mean(), r[:, 1].mean(), ra[0], ra[1]))
