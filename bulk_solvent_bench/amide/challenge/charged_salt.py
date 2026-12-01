#!/usr/bin/env python3
# Challenge on charged groups vs salt (2026-11-29; user: "Charged side chains being challenged tells me our electric
# field is not quite right. Salt affects that").  Mean per itr (whole cell, 4 copies) of sum E = w*d^2 over:
#   pos  Arg NE/CZ/NH1/NH2, Lys NZ, N-terminal N (residue 1 of each copy)
#   neg  Asp OD1/OD2/CG, Glu OE1/OE2/CD
#   oth  every other protein atom
# usage: charged_salt.py first last rundir ...
import sys, os, numpy as np
i0, i1 = int(sys.argv[1]), int(sys.argv[2])
POS = {('ARG', a) for a in ('NE', 'CZ', 'NH1', 'NH2')} | {('LYS', 'NZ')}
NEG = {('ASP', a) for a in ('OD1', 'OD2', 'CG')} | {('GLU', a) for a in ('OE1', 'OE2', 'CD')}
skip = ('HOH', 'WAT', 'NH4', 'ACY')
print('%-16s %6s %6s %6s %6s' % ('run', 'pos', 'neg', 'oth', 'chg%'))
for D in sys.argv[3:]:
    acc = []
    for i in range(i0, i1 + 1):
        f = '%s/restraints_challenge_vs_weight_%d.txt' % (D, i)
        if not os.path.exists(f): continue
        p = n = o = 0.
        for l in open(f):
            x = l.split()
            if len(x) < 7 or x[4] in skip or int(x[6]) > 256: continue
            e = float(x[0]); k = (x[4], x[3])
            if k in POS or (x[3] == 'N' and (int(x[6]) - 1) % 64 == 0): p += e
            elif k in NEG: n += e
            else: o += e
        acc.append((p, n, o))
    if not acc: continue
    p, n, o = np.mean(acc, axis=0)
    print('%-16s %6.1f %6.1f %6.1f %5.0f%%' % (os.path.basename(D).replace('ff19_opc_', ''), p, n, o, 100 * (p + n) / (p + n + o)))
