#!/usr/bin/env python3
# The restraints that switch on/off: how heavy are they, how long are their on/off runs, and how much of the
# per-iteration churn (>1.3x or on/off) do they carry?  usage: wswitch.py rundir i0 i1
import sys, os, numpy as np
D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def load(i):
    w = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = float(l[60:66]) * 0.01
    return w
W = [load(i) for i in range(i0, i1 + 1)]
keys = sorted(set().union(*W)); A = np.array([[w.get(k, 0.0) for w in W] for k in keys]); on = A > 0
sw = ~on.all(1)
print('# %s itr %d-%d' % (D, i0, i1))
for name, sel in (('always on', ~sw), ('switching', sw)):
    a = A[sel]; v = a[a > 0]
    print('%-10s n %4d  weight when on: median %.3f  10%% %.3f  90%%  %.3f  share of total weight %.3f' % (
        name, sel.sum(), np.median(v), np.percentile(v, 10), np.percentile(v, 90), a.sum() / A.sum()))
a = A[sw]; both = (a[:, 1:] > 0) & (a[:, :-1] > 0)
r = np.abs(np.log(np.where(both, a[:, 1:], 1) / np.where(both, a[:, :-1], 1)))
print('per-itr events: switching restraints >1.3x %d, on/off %d;  always-on >1.3x %d' % (
    (r[both] > np.log(1.3)).sum(), np.abs(np.diff(on[sw].astype(int), axis=1)).sum(),
    (np.abs(np.diff(np.log(A[~sw]), axis=1)) > np.log(1.3)).sum()))
runs = {True: [], False: []}
for row in on[sw]:
    b = np.flatnonzero(np.diff(row.astype(int))) + 1; seg = np.split(row, b)
    for s in seg[1:-1]: runs[bool(s[0])].append(len(s))       # interior runs only
for k in (True, False):
    x = np.array(runs[k]); print('%s runs: n %d  median %d itr  25%% %d  75%% %d  max %d' % (
        'on ' if k else 'off', len(x), np.median(x), np.percentile(x, 25), np.percentile(x, 75), x.max()))
print('fraction of time on (switchers): median %.2f' % np.median(on[sw].mean(1)))
