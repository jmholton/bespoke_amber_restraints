#!/usr/bin/env python3
# Releases late in a run: per 25-itr window, mean restraints switched off per itr (weight >0 -> absent in
# actual_restraints_N.pdb, protein only) and the share of active protein restraints that are released per itr.
# usage: rel_end.py rundir [rundir ...]
import sys, os, numpy as np
def load(D, i):
    s = set()
    for l in open('%s/actual_restraints_%d.pdb' % (D, i)):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in ('HOH', 'WAT', 'NH4', 'ACY') and int(l[22:26]) <= 256:
            s.add((l[21], l[22:26], l[12:16]))
    return s
wins = [(26, 50), (51, 75), (76, 100), (101, 125), (126, 150), (151, 175), (176, 199)]
print('%-16s ' % 'run' + ' '.join('%9s' % ('%d-%d' % w) for w in wins) + '   active@199')
for D in sys.argv[1:]:
    S = {i: load(D, i) for i in range(25, 200) if os.path.exists('%s/actual_restraints_%d.pdb' % (D, i))}
    out = []
    for a, b in wins:
        r = [len(S[i-1] - S[i]) for i in range(a, b + 1) if i in S and i-1 in S]
        out.append('%9.1f' % np.mean(r) if r else '%9s' % '-')
    print('%-16s ' % os.path.basename(D).replace('ff19_opc_', '') + ' '.join(out) + '   %d' % len(S.get(199, ())))
