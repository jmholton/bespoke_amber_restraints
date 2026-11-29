#!/usr/bin/env python3
# Does a release cycle move the restraint's reference point?  Compare ref-point position (actual_restraints_N.pdb
# xyz) just before switch-off and just after switch-on, against always-on restraints over the same lag; and
# per-restraint ref-point displacement first-half-mean vs second-half-mean of the window, switchers vs always-on.
# usage: wref.py rundir i0 i1
import sys, numpy as np
D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
def load(i):
    w = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            w[(l[21], l[22:26], l[12:16])] = (float(l[60:66]), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return w
W = [load(i) for i in range(i0, i1 + 1)]; T = len(W)
keys = sorted(set().union(*W))
jump, ctrl = [], {}
for k in keys:
    on = [k in w for w in W]
    if all(on):
        for lag in range(2, 16): ctrl.setdefault(lag, []).extend(np.linalg.norm(W[t+lag][k][1] - W[t][k][1]) for t in range(0, T - lag, 5))
        continue
    t = 1
    while t < T:
        if on[t-1] and not on[t]:
            u = t
            while u < T and not on[u]: u += 1
            if u < T: jump.append((u - t + 1, np.linalg.norm(W[u][k][1] - W[t-1][k][1])))
            t = u
        t += 1
j = np.array(jump)
print('# %s itr %d-%d: ref-point move across an off period (A)' % (D, i0, i1))
for lag in (5, 6, 8, 10, 15):
    s = j[j[:, 0] == lag][:, 1] if lag < 15 else j[j[:, 0] >= 15][:, 1]
    c = np.array(ctrl.get(min(lag, 15), [np.nan]))
    if len(s): print('  gap %s itr: released n %4d median %.3f  >0.1 A %.2f | always-on same lag median %.3f  >0.1 A %.2f' % (
        lag if lag < 15 else '>=15', len(s), np.median(s), (s > 0.1).mean(), np.median(c), (c > 0.1).mean()))
