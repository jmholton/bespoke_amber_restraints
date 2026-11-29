#!/usr/bin/env python3
# Per-atom B continuations (itr 201-300) vs their source runs: per 25-itr window, protein restraints released per itr,
# active protein restraints, sum of weights, and how many sit at the run's top weight (pegged).
# usage: rel_pB.py rundir [rundir ...]
import sys, os, numpy as np
def load(D, i):
    s = {}
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            s[(l[21], l[22:26], l[12:16])] = float(l[60:66]) * 0.01
    return s
wins = [(101, 125), (176, 200), (201, 225), (226, 250), (251, 275), (276, 300)]
print('%-12s %-9s' % ('run', 'window') + '  rel/itr  active  sumw   maxw  n>=0.9max')
for D in sys.argv[1:]:
    src = D.replace('_pBg', '').replace('_pB', '')
    for a, b in wins:
        get = lambda i: (D if i > 200 and os.path.exists('%s/actual_restraints_%d.pdb' % (D, i)) else src)
        S = {}
        for i in range(a - 1, b + 1):
            d = get(i)
            if os.path.exists('%s/actual_restraints_%d.pdb' % (d, i)): S[i] = load(d, i)
        r = [len(set(S[i-1]) - set(S[i])) for i in range(a, b + 1) if i in S and i-1 in S]
        if not r: continue
        act = np.mean([len(S[i]) for i in range(a, b + 1) if i in S])
        sw = np.mean([sum(S[i].values()) for i in range(a, b + 1) if i in S])
        mx = max(max(S[i].values()) for i in range(a, b + 1) if i in S)
        npg = np.mean([sum(w >= 0.9 * mx for w in S[i].values()) for i in range(a, b + 1) if i in S])
        print('%-12s %-9s %8.1f %7.0f %6.0f %6.1f %6.1f' % (os.path.basename(D).replace('ff19_opc_s68_', ''), '%d-%d' % (a, b), np.mean(r), act, sw, mx, npg))
