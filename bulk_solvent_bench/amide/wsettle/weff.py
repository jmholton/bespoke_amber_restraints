#!/usr/bin/env python3
# Release cycles vs block drift.  Effective weight = block mean of w including the off iterations (0).
# (1) releases per iteration (synchronised bursts would not average out over a block)
# (2) adjacent 25-itr blocks: median |ln| change of effective weight and of duty cycle, vs odd/even split of the same
#     50 itr (what asynchronous ~11-itr cycles alone would give)
# usage: weff.py rundir i0 i1
import sys, numpy as np
D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def load(i):
    w = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = float(l[60:66]) * 0.01
    return w
W = [load(i) for i in range(i0, i1 + 1)]
keys = sorted(set().union(*W)); A = np.array([[w.get(k, 0.0) for w in W] for k in keys])
off = ((A[:, :-1] > 0) & (A[:, 1:] == 0)).sum(0); onn = ((A[:, :-1] == 0) & (A[:, 1:] > 0)).sum(0)
print('# %s itr %d-%d' % (D, i0, i1))
print('releases per itr: mean %.1f sd %.1f (Poisson sd %.1f), max %d;  re-entries mean %.1f' % (off.mean(), off.std(), np.sqrt(off.mean()), off.max(), onn.mean()))
ac = np.corrcoef(off[:-1], off[1:])[0, 1]; print('lag-1 autocorr of release count %.2f; series: %s' % (ac, ' '.join(map(str, off))))
def cmpb(x, y):
    sel = (x + y) > 0; ex, ey = x[sel], y[sel]
    return np.median(np.abs(np.log((ex + 1e-3) / (ey + 1e-3)))), np.abs(ex - ey).sum() / (ex + ey).sum() * 2
for b0 in range(0, A.shape[1] - 49, 25):
    blk = A[:, b0:b0 + 50]; a, b = blk[:, :25].mean(1), blk[:, 25:].mean(1); o, e = blk[:, 0::2].mean(1), blk[:, 1::2].mean(1)
    fa, fb = (blk[:, :25] > 0).mean(1), (blk[:, 25:] > 0).mean(1); fo, fe = (blk[:, 0::2] > 0).mean(1), (blk[:, 1::2] > 0).mean(1)
    m1, r1 = cmpb(a, b); m2, r2 = cmpb(o, e)
    print('itr %d-%d vs %d-%d: eff-weight R %.3f (odd/even %.3f); mean |duty change| %.3f (odd/even %.3f)' % (
        i0 + b0, i0 + b0 + 24, i0 + b0 + 25, i0 + b0 + 49, r1, r2, np.abs(fa - fb).mean(), np.abs(fo - fe).mean()))
