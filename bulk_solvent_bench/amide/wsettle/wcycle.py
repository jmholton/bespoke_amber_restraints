#!/usr/bin/env python3
# Release cycles or drift?  Per-restraint weight time series over itr i0..i1 (actual_restraints_N.pdb, protein only).
# Lag curve of median |ln w(t+L)/w(t)| (saturates -> bounded cycling; keeps rising -> drift), per-step move pattern,
# and the change in each restraint's 100-itr mean weight between windows (does the time-average settle?).
# usage: wcycle.py rundir i0 i1
import sys, os, numpy as np
D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def load(i):
    w = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = float(l[60:66])
    return w
its = [i for i in range(i0, i1 + 1) if os.path.exists('%s/actual_restraints_%d.pdb' % (D, i))]
W = [load(i) for i in its]
keys = sorted(set().union(*W))
A = np.array([[w.get(k, 0.0) for w in W] for k in keys])     # 0 = off (below cutoff)
on = A > 0; always = on.all(1)
print('# %s itr %d-%d: %d restraints ever on, %d on throughout, %d switch on/off (%.1f switches each, median)' % (
    D, its[0], its[-1], len(keys), always.sum(), (~always).sum(),
    np.median(np.abs(np.diff(on[~always].astype(int), axis=1)).sum(1)) if (~always).any() else 0))
L = np.log(A[always] * 0.01)
print('# always-on: median weight %.3f; per-restraint sd of ln w over the window: median %.3f' % (np.exp(np.median(L)), np.median(L.std(1))))
print('# lag curve (always-on): lag  median|ln ratio|  frac>1.3x')
for lag in (1, 2, 5, 10, 25, 50, 100, 200, 300, 400, 500, 700, 900):
    if lag >= L.shape[1]: break
    d = np.abs(L[:, lag:] - L[:, :-lag]); print('  %4d  %.3f  %.3f' % (lag, np.median(d), (d > np.log(1.3)).mean()))
s = np.sign(np.diff(L, axis=1)); m = s != 0
print('# per step (always-on): unchanged %.2f  up %.2f  down %.2f; median step |ln| when moved %.3f' % (
    (~m).mean(), (s > 0).mean(), (s < 0).mean(), np.median(np.abs(np.diff(L, axis=1))[m])))
# sign autocorrelation of moves: sawtooth (many small downs, one big up) vs random
d1 = np.diff(L, axis=1)
up = d1[d1 > 0]; dn = d1[d1 < 0]
print('# moves: up n=%d median %.3f  down n=%d median %.3f  (sum up %.1f, sum down %.1f)' % (len(up), np.median(up), len(dn), np.median(dn), up.sum(), dn.sum()))
nb = L.shape[1] // 100
if nb >= 2:
    M = np.array([L[:, b*100:(b+1)*100].mean(1) for b in range(nb)])
    print('# 100-itr window means (always-on): median |change| between successive windows: ' +
          ' '.join('%.3f' % np.median(np.abs(M[b+1] - M[b])) for b in range(nb - 1)))
    h = L.shape[1] // 2
    E, O = L[:, 0::2].mean(1), L[:, 1::2].mean(1)
    print('# halves of window: median |mean1 - mean2| %.3f  vs odd/even itr noise %.3f' % (
        np.median(np.abs(L[:, :h].mean(1) - L[:, h:].mean(1))), np.median(np.abs(E - O))))
