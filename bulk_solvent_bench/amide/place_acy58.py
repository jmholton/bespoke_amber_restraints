#!/usr/bin/env python3
"""Acetate on crystal water HOH58 (2026-11-30): HOH58 sits 3.12 A from His64 ND1 and 3.04 A from Arg62 NH2 (copies:
waters 58/179/300/421, His 64+64k, Arg 62+64k).  One carboxylate O goes on the HOH58 site, and the rest of the
acetate turned to the orientation farthest from protein and ion heavy atoms (full scan; a first try along the
direction away from the ND1/NH2 midpoint put OXT 2.6 A from Pro41 O and CH3 2.7 A from Tyr42 C); the acetate's own
geometry is kept (rigid copy of an existing ACY).  The 4 ACY farthest from protein are moved, so the salt is
unchanged; waters with O within 2.3 A of a placed acetate heavy atom are deleted.   usage: place_acy58.py amberme.pdb"""
import sys, numpy as np
f = sys.argv[1]; L = open(f).read().split('\n')
cell = np.array([float(x) for x in [l for l in L if l.startswith('CRYST1')][0][6:33].split()])
isat = lambda l: l.startswith(('ATOM', 'HETATM'))
xyz = lambda l: np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
rn = lambda l: int(l[22:26])
def img(p, q): d = q - p; return p + d - cell * np.round(d / cell)     # image of q nearest p
atoms = [l for l in L if isat(l)]
get = lambda res, num, name: xyz([l for l in atoms if l[17:20] == res and rn(l) == num and l[12:16] == name][0])
prot = np.array([xyz(l) for l in atoms if l[17:20] not in ('HOH', 'WAT', 'ACY', 'NH4') and l[76:78].strip() != 'H'])
def mind(p, q): d = q - p; d -= cell * np.round(d / cell); return np.sqrt((d ** 2).sum(1)).min()
acys = sorted({rn(l) for l in atoms if l[17:20] == 'ACY'}, key=lambda r: -mind(get('ACY', r, ' C  '), prot))
place, drop = {}, set()
for k in range(4):
    s = get('HOH', 58 + 121 * k, ' O  '); nd1 = img(s, get('HIS', 64 + 64 * k, ' ND1')); nh2 = img(s, get('ARG', 62 + 64 * k, ' NH2'))
    w47 = img(s, get('HOH', 47 + 121 * k, ' O  '))
    assert abs(np.linalg.norm(nd1 - s) - 3.12) < 0.1 and abs(np.linalg.norm(nh2 - s) - 3.04) < 0.1, k
    u = s - (nd1 + nh2) / 2; u /= np.linalg.norm(u)
    t0 = w47 - s; t0 -= t0.dot(u) * u; t0 /= np.linalg.norm(t0); v0 = np.cross(u, t0)
    r = acys[k]; A = {l[12:16]: xyz(l) for l in atoms if l[17:20] == 'ACY' and rn(l) == r}
    # template frame: e1 = O->C, e2 = in-plane toward OXT (perpendicular part), e3 = normal
    e1 = A[' C  '] - A[' O  ']; e1 /= np.linalg.norm(e1)
    e2 = A[' OXT'] - A[' C  ']; e2 -= e2.dot(e1) * e1; e2 /= np.linalg.norm(e2); e3 = np.cross(e1, e2)
    R_t = np.array([e1, e2, e3])
    # full orientation scan with the anchoring O fixed on the HOH58 site: O->C direction over ~400 directions on the
    # sphere (those keeping C at least 3.2 A from ND1 and NH2, i.e. pointing away from them) x 36 turns about it; keep
    # the orientation whose C, OXT and CH3 are farthest from protein and ion heavy atoms
    fixed = np.array([xyz(l) for l in atoms if l[76:78].strip() != 'H' and l[17:20] not in ('HOH', 'WAT')
                      and not (l[17:20] == 'ACY' and rn(l) == r)])
    best = None; ng = 400; gi = np.arange(ng) + 0.5
    for zc, ph in zip(1 - 2 * gi / ng, np.pi * (1 + 5 ** 0.5) * gi):
        uu = np.array([np.sqrt(1 - zc * zc) * np.cos(ph), np.sqrt(1 - zc * zc) * np.sin(ph), zc])
        c = s + 1.26 * uu
        if min(np.linalg.norm(c - nd1), np.linalg.norm(c - nh2)) < 3.2: continue
        a0 = np.cross(uu, [1, 0, 0] if abs(uu[0]) < 0.9 else [0, 1, 0]); a0 /= np.linalg.norm(a0); b0 = np.cross(uu, a0)
        for ang in np.radians(np.arange(0, 360, 10)):
            t = np.cos(ang) * a0 + np.sin(ang) * b0; R_n = np.array([uu, t, np.cross(uu, t)])
            new = {n: s + R_n.T @ (R_t @ (p - A[' O  '])) for n, p in A.items()}
            dmin = min(mind(new[n], fixed) for n in (' OXT', ' CH3', ' C  '))
            if best is None or dmin > best[0]: best = (dmin, new, np.degrees(np.arccos(max(-1, min(1, uu.dot(u))))))
    new = best[1]
    place[r] = new
    heavy = [p for n, p in new.items() if n.strip()[0] != 'H']
    for l in atoms:
        if l[17:20] == 'HOH' and l[12:16] == ' O  ' and min(mind(h, xyz(l)[None]) for h in heavy) < 2.3: drop.add(rn(l))
    print('copy %d: ACY %d -> HOH %d site; O->C %3.0f deg from the away-from-ND1/NH2 direction; closest protein heavy atom %.2f A' % (k + 1, r,
          58 + 121 * k, best[2], min(mind(h, prot) for h in heavy)))
out = []
for l in L:
    if isat(l) and l[17:20] == 'HOH' and rn(l) in drop: continue
    if isat(l) and l[17:20] == 'ACY' and rn(l) in place:
        l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(place[rn(l)][l[12:16]]) + l[54:]
    out.append(l)
open(f, 'w').write('\n'.join(out))
print('waters deleted:', sorted(drop))
