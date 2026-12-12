#!/usr/bin/env python3
# His64 / Cys12 / Cys63 restraint energy per copy (w d^2 from restraints_challenge_vs_weight_N.txt), itr i0-i1.
# Copies 3+4 carry the alt-B Cys12/Cys63 graft (setup_s68_builds.sh), copies 1+2 alt A.  Is the His64 strain tied to
# the disulfide conformer?   usage: his64_copy.py i0 i1 run [run ...]
import sys, os, numpy as np
# settings (environment variables; see compute_settings.sourceme.template):
AMBER_WORK = os.environ.get("AMBER_WORK") or os.getcwd()
i0, i1 = int(sys.argv[1]), int(sys.argv[2]); H = AMBER_WORK + '/1aho_hurry_test'
atoms = [('HIS', 64, 'NE2'), ('HIS', 64, 'CE1'), ('HIS', 64, 'OXT'), ('HIS', 64, 'O'), ('CYS', 63, 'SG'), ('CYS', 12, 'SG'), ('CYS', 63, 'CB'), ('CYS', 12, 'CB')]
# alt-B graft copies and His64 tautomer per copy (setup_s68_mix64.sh); runs not listed: graft in copies 3+4, tautomer
# from the run name's second letter (s68_DE -> HIE64)
GB = {'DDsw': (1, 2), 'DEsw': (1, 2), 'DDb13': (1, 3), 'DEb13': (1, 3), 'LS1': (3, 4), 'LS2': (2, 3), 'LS3': (1, 2), 'LS4': (1, 4)}
P64 = {'DX': 'EEDD', 'DY': 'DDEE', 'LS1': 'EDED', 'LS2': 'DEDE', 'LS3': 'EDED', 'LS4': 'DEDE',
       'DP_u': 'PPPP', 'DZ_u': 'EEPP', 'DZr_u': 'PPEE'}   # P = HIP64 (setup_s68_hip64.sh)
print('%-12s %-9s %s' % ('run', 'atom', '   copy1    copy2    copy3    copy4     A-mean B-mean'))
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
    v6 = r.split('s68_')[-1]; gb = GB.get(v6, (3, 4)); p64 = P64.get(v6, (v6[1] if len(v6) > 1 else '?') * 4)
    st = ['%s%s' % ('B' if c + 1 in gb else 'A', p64[c]) for c in range(4)]
    print('%-12s %-9s %s' % (r, 'state', ' '.join('%8s' % x for x in st)))
    for a in atoms:
        v = [E.get((a[0], a[1], a[2], c), 0) / max(n, 1) for c in range(4)]
        vA = np.mean([v[c] for c in range(4) if c + 1 not in gb]); vB = np.mean([v[c] for c in range(4) if c + 1 in gb])
        print('%-12s %-9s %s   %.3f  %.3f' % (r, '%s%d %s' % (a[0][0] + a[0][1:].lower(), a[1], a[2]), ' '.join('%8.3f' % x for x in v), vA, vB))
