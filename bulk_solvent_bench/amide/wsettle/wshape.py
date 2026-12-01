#!/usr/bin/env python3
# Shape of an on/off cycle: weight just before switching off and just after switching back on, off-run length
# histogram, and a few example series.  usage: wshape.py rundir i0 i1
import sys, os, numpy as np, collections
D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def load(i):
    w = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = float(l[60:66]) * 0.01
    return w
W = [load(i) for i in range(i0, i1 + 1)]
keys = sorted(set().union(*W)); A = np.array([[w.get(k, 0.0) for w in W] for k in keys])
pre, post, offlen = [], [], collections.Counter()
for row in A:
    for t in range(1, len(row)):
        if row[t-1] > 0 and row[t] == 0: pre.append(row[t-1])
        if row[t-1] == 0 and row[t] > 0: post.append(row[t])
    on = row > 0; b = np.flatnonzero(np.diff(on.astype(int))) + 1
    for s in np.split(on, b)[1:-1]:
        if not s[0]: offlen[len(s)] += 1
pre, post = np.array(pre), np.array(post)
print('# %s itr %d-%d' % (D, i0, i1))
print('weight just before off: median %.3f 10%% %.3f 90%% %.3f;  frac < 0.2: %.2f' % (np.median(pre), *np.percentile(pre, [10, 90]), (pre < 0.2).mean()))
print('weight just after on:   median %.3f 10%% %.3f 90%% %.3f' % (np.median(post), *np.percentile(post, [10, 90])))
print('off-run lengths: ' + ' '.join('%d:%d' % (k, offlen[k]) for k in sorted(offlen)[:15]))
sw = [k for k, row in enumerate(A) if (row == 0).any() and (row > 0).any()]
rng = np.random.default_rng(1)
for k in rng.choice(sw, 4, replace=False):
    print(' '.join(keys[k]).replace('  ', ' ') + ': ' + ' '.join('%.2f' % x if x else '-' for x in A[k][:60]))
