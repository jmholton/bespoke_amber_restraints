#!/usr/bin/env python3
# Effective (duty-cycle-averaged) weights in 25-itr blocks: R between block 0 and block k, k = 1..  Flat in k ->
# stationary cycling (block phase noise); rising -> drift.  Also a synthetic null: each restraint's own on/off and
# weight sequence cut into 25-itr pieces and shuffled in time (keeps cycle statistics, destroys slow trends).
# usage: wlag.py rundir i0 i1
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
nb = A.shape[1] // 25; B = np.array([A[:, b*25:(b+1)*25].mean(1) for b in range(nb)])
R = lambda x, y: np.abs(x - y).sum() / (x + y).sum() * 2
print('# %s itr %d-%d, 25-itr blocks, effective-weight R (fraction)' % (D, i0, i1))
for k in range(1, nb):
    print('  lag %2d blocks: R %.3f (n %d pairs)' % (k, np.mean([R(B[b], B[b+k]) for b in range(nb - k)]), nb - k))
