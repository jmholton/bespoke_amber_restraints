#!/usr/bin/env python3
"""Free-set-zeroed reference (2026-11-29; user: "try making a reference map with zeroed out Rfree").
The run reference (centroids/minRfree.mtz 2FOFCWT/PH2FOFCWT = reference.mtz, Fref/PHIref) with every test-set
reflection (R-free-flags == 0, as alt48_001.eff test_flag_value=0; same flags as refme.mtz) set missing (MNF), so
those terms contribute zero to both maps made from it: reference.map and diff.com's Fref - k Fc difference map
(a numeric 0 would instead give -kFc there).
usage: make_nofree.py reference.mtz flags.mtz out.mtz"""
import sys, numpy as np, gemmi
ref, fl, out = sys.argv[1:4]
m = gemmi.read_mtz_file(ref); f = gemmi.read_mtz_file(fl)
fd = np.array(f, copy=False); col = [c.label for c in f.columns]
free = {tuple(int(x) for x in r[:3]) for r in fd if r[col.index('R-free-flags')] == 0}
d = np.array(m, copy=True); hkl = [tuple(int(x) for x in r[:3]) for r in d]
isf = np.array([h in free for h in hkl]); iF = [c.label for c in m.columns].index('Fref')
d[isf, iF] = np.nan; d[isf, iF + 1] = np.nan
m.set_data(d); m.history = list(m.history) + ['free set (flag 0) set missing by make_nofree.py']
m.write_to_file(out)
print('%s: %d reflections, %d free set missing (of %d flag-0 in %s)' % (out, len(d), isf.sum(), len(free), fl))
