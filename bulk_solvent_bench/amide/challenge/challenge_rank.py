#!/usr/bin/env python3
# Most-challenged runs (2026-11-29; user: "evaluate not the most-restrained but rather the most-challenged runs ... which
# atoms are most unhappy. amber restraint energy is another metric").
# Per run, over a window of iterations (default: the last 25 available):
#   chal   mean over itr of sum E (E = w*d^2, col 1 of restraints_challenge_vs_weight_N.txt), whole cell
#   prot   same, protein atoms only (residue <= 256, not HOH/NH4/ACY)
#   top10  share of chal carried by the 10 most-challenged atoms (mean over itr)
#   Erst   Amber RESTRAINT energy, kcal/mol, from the "A V E R A G E S" block of amber_N.out (production segment)
# Atoms: mean E per atom in the window, folded to residue-in-copy ((r-1)%64+1), summed over copies and runs.
# usage: challenge_rank.py [-w N] [-e lastitr] rundir ...   -> table on stdout; atoms to atoms_<tag>.txt
import sys, os, re, collections, numpy as np
args = sys.argv[1:]; W = 25; E = None; tag = 'all'
while args and args[0].startswith('-'):
    o = args.pop(0); v = args.pop(0)
    if o == '-w': W = int(v)
    elif o == '-e': E = int(v)
    elif o == '-t': tag = v
skip = ('HOH', 'WAT', 'NH4', 'ACY', 'Na+', 'Cl-', 'NA', 'CL')
def chal(D, i):
    out = {}
    for l in open('%s/restraints_challenge_vs_weight_%d.txt' % (D, i)):
        f = l.split()
        if len(f) < 7: continue
        out[(f[3], f[4], f[5], int(f[6]))] = float(f[0])
    return out
def erst(D, i):
    try: t = open('%s/amber_%d.out' % (D, i)).read()
    except OSError: return None
    k = t.rfind('A V E R A G E S')
    if k < 0: return None
    m = re.search(r'RESTRAINT\s*=\s*([-\d.]+)', t[k:])
    return float(m.group(1)) if m else None
agg = collections.defaultdict(float); rows = []
for D in args:
    its = sorted(int(m.group(1)) for m in (re.match(r'restraints_challenge_vs_weight_(\d+)\.txt$', f) for f in os.listdir(D)) if m)
    if E: its = [i for i in its if i <= E]
    its = its[-W:]
    if not its: continue
    tot, prot, top, er = [], [], [], []; peratom = collections.defaultdict(float)
    for i in its:
        c = chal(D, i)
        v = sorted(c.values(), reverse=True)
        tot.append(sum(v)); top.append(sum(v[:10]) / max(sum(v), 1e-9))
        prot.append(sum(e for k, e in c.items() if k[1] not in skip and k[3] <= 256))
        for k, e in c.items(): peratom[k] += e / len(its)
        x = erst(D, i)
        if x is not None: er.append(x)
    name = os.path.basename(D.rstrip('/')).replace('ff19_opc_', '')
    best = max(peratom, key=peratom.get)
    rows.append((np.mean(tot), name, its[0], its[-1], np.mean(prot), np.mean(top), np.mean(er) if er else float('nan'),
                 '%s %s %d %.2f' % (best[0], best[1], best[3], peratom[best])))
    for k, e in peratom.items():
        if k[1] in skip or k[3] > 256: agg[('solvent', k[1], k[0])] += e
        else: agg[(k[1], (k[3] - 1) % 64 + 1, k[0])] += e
print('%-16s %-9s %7s %7s %6s %8s   %s' % ('run', 'itr', 'chal', 'prot', 'top10', 'Erst', 'worst atom (mean E)'))
for r in sorted(rows, reverse=True):
    print('%-16s %-9s %7.1f %7.1f %5.0f%% %8.1f   %s' % (r[1], '%d-%d' % (r[2], r[3]), r[0], r[4], 100 * r[5], r[6], r[7]))
with open(os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), 'atoms_%s.txt' % tag), 'w') as f:
    f.write('# mean E per itr, summed over copies and over %d runs (protein folded to residue-in-copy)\n' % len(rows))
    for k, e in sorted(agg.items(), key=lambda x: -x[1])[:60]:
        f.write('%-8s %4s %-4s %8.2f  %.2f/run\n' % (k[0], k[1], k[2], e, e / len(rows)))
