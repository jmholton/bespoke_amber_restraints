#!/usr/bin/env python3
# Do restraint weights settle?  Reads actual_restraints_N.pdb (B column = weight/pdbscale) for a run, protein atoms
# only (residues 1-256, keyed by chain+resSeq+atom name), and per iteration reports: number restrained, median weight
# (B units), churn vs previous iteration (fraction with |ln w ratio| > ln 1.3, median |ln ratio|, restraints switched
# on/off), and drift over lags of 25 and 100 iterations.  usage: wsettle.py rundir [step]
import sys, os, numpy as np
D = sys.argv[1]; step = int(sys.argv[2]) if len(sys.argv) > 2 else 1
def load(i):
    f = '%s/actual_restraints_%d.pdb' % (D, i)
    if not os.path.exists(f): return None
    w = {}
    for l in open(f):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = float(l[60:66])
    return w
its = sorted(int(f[18:-4]) for f in os.listdir(D) if f.startswith('actual_restraints_') and f[18:-4].isdigit())
W = {i: load(i) for i in its}
def cmp(a, b):
    k = set(a) & set(b); r = np.array([np.log(b[x] / a[x]) for x in k if a[x] > 0 and b[x] > 0])
    return len(set(a) ^ set(b)), (np.abs(r) > np.log(1.3)).mean(), np.median(np.abs(r)), np.median(r)
print('# %s' % D)
print('# itr  n  medW  | vs prev: on/off frac>1.3x med|lnr| | lag25: frac>1.3x med|lnr| signed | lag100: frac>1.3x med|lnr| signed')
for i in its[::step]:
    w = W[i]; s = '%5d %4d %7.3f' % (i, len(w), np.median(list(w.values())))
    for L in (1, 25, 100):
        if i - L in W and W[i - L]:
            o, f, m, sg = cmp(W[i - L], w)
            s += ('  | %3d %5.3f %5.3f' % (o, f, m)) if L == 1 else ('  | %5.3f %5.3f %+6.3f' % (f, m, sg))
        else: s += '  | ' + ' ' * (15 if L == 1 else 19)
    print(s)
