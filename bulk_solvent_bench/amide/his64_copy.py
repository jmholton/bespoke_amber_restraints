#!/usr/bin/env python3
# His64 / Cys12 / Cys63 restraint energy per copy (w d^2 from restraints_challenge_vs_weight_N.txt), itr i0-i1.
# Copies 3+4 carry the alt-B Cys12/Cys63 graft (setup_s68_builds.sh), copies 1+2 alt A.  Is the His64 strain tied to
# the disulfide conformer?   usage: his64_copy.py i0 i1 run [run ...]
import sys, os, numpy as np
i0, i1 = int(sys.argv[1]), int(sys.argv[2]); H = '/scratch/jamesh/projects/amber/1aho_hurry_test'
atoms = [('HIS', 64, 'NE2'), ('HIS', 64, 'CE1'), ('HIS', 64, 'OXT'), ('HIS', 64, 'O'), ('CYS', 63, 'SG'), ('CYS', 12, 'SG'), ('CYS', 63, 'CB'), ('CYS', 12, 'CB')]
print('%-12s %-9s %s' % ('run', 'atom', '   copy1(A) copy2(A) copy3(B) copy4(B)   A-mean B-mean'))
for r in sys.argv[3:]:
    D = '%s/ff19_opc_%s' % (H, r); E = {}; n = 0
    for i in range(i0, i1 + 1):
        f = '%s/restraints_challenge_vs_weight_%d.txt' % (D, i)
        if not os.path.exists(f): continue
        n += 1
        for l in open(f):
            p = l.split()
            if len(p) < 7: continue
            try: res = int(l.rstrip()[-4:])
            except ValueError: continue
            name = p[3]; rn = p[4]; c = (res - 1) // 64; rr = (res - 1) % 64 + 1
            E[(rn, rr, name, c)] = E.get((rn, rr, name, c), 0) + float(p[0])
    for a in atoms:
        v = [E.get((a[0], a[1], a[2], c), 0) / max(n, 1) for c in range(4)]
        print('%-12s %-9s %s   %.3f  %.3f' % (r, '%s%d %s' % (a[0][0] + a[0][1:].lower(), a[1], a[2]), ' '.join('%8.3f' % x for x in v), (v[0] + v[1]) / 2, (v[2] + v[3]) / 2))
