#!/usr/bin/env python3
# Split crowded Lennard-Jones atom types of an Amber topology into exact copies, so that pmemd's long-range vdW
# correction cannot overflow.
#
# The bug (Amber22 and Amber 26 pmemd, sander; fixed in AmberClassic msander, issue #6): pme_force.F90
# vdw_correction sums gbl_nvdwcls(i) * gbl_nvdwcls(j) * cn2 over LJ type pairs with the atom counts multiplied as
# 32-bit integers.  Once two types with a nonzero B coefficient have count_i * count_j > 2^31 - 1 (one type with more
# than 46340 atoms is enough), the product wraps and the correction comes out wrong.  It is a constant, so forces and
# NVT trajectories are unaffected, but VDWAALS / EPtot are off by a constant and the printed pressure by 2 dE / V
# (pmemd's virial for it is -2 E per axis): +669 bar measured for a 4x4x6 1aho supercell (653,568 atoms), about
# +290 to +385 bar for the 6c2r 2x2x2 supercells.  Single 1aho cells are far below the limit.
#
# The fix: atoms of a crowded type are divided, by atom order, into k contiguous blocks; blocks 2..k get new types
# whose A and B coefficients against every type (off-diagonal / NBFIX values included) are copied from the original
# type, so every pair interaction is unchanged.  ParmEd's addLJType is not used because it recomputes the coefficients
# from combining rules.  Split the padded topology (the one with the most waters): strips of it by cpptraj V7 and
# ParmEd keep the types apart, so every topology made from it stays below the limit.
#
# usage: split_ljtypes.py in.prmtop [out.prmtop]   split if needed (no out.prmtop: rewrite in.prmtop in place)
#        split_ljtypes.py check in.prmtop          exit status 1 if pmemd would overflow, else 0
# Needs ParmEd (amber.python).  Run through split_ljtypes.com, which finds a python with ParmEd.
import sys, numpy as np
from parmed.amber import AmberFormat

LIM = 2**31 - 1
args = sys.argv[1:]
check = bool(args) and args[0] == 'check'
if check: args = args[1:]
if not 1 <= len(args) <= 2:
    sys.exit('usage: split_ljtypes.py [check] in.prmtop [out.prmtop]')
src = args[0]; dst = args[1] if len(args) > 1 else src

p = AmberFormat(src)
d = p.parm_data
nt = d['POINTERS'][1]
idx = np.array(d['ATOM_TYPE_INDEX'])
nbi = np.array(d['NONBONDED_PARM_INDEX']).reshape(nt, nt)
A = np.array(d['LENNARD_JONES_ACOEF']); B = np.array(d['LENNARD_JONES_BCOEF'])
cnt = np.bincount(idx, minlength=nt + 1)[1:].astype(np.int64)
# a negative index points at the 10-12 HBOND tables, which vdw_correction skips (ic > 0 only)
nz = np.array([[nbi[i, j] > 0 and B[nbi[i, j] - 1] != 0 for j in range(nt)] for i in range(nt)])
box = d.get('BOX_DIMENSIONS', [0, 0, 0, 0])[1:4]
vol = float(np.prod(box)) if len(box) == 3 else 0.0

def overflow_error(counts, nonzero, coef_b):
    # correction energy pmemd prints minus the true one (kcal/mol), for cut 9 A; scales as 1/cut^3
    prod = np.outer(counts, counts); wrapped = ((prod + 2**31) % 2**32) - 2**31
    pre = 2 * np.pi / (3 * 9.0 ** 3)
    return -pre * ((wrapped - prod) * coef_b * nonzero).sum() / vol if vol > 0 else 0.0

bmat = np.array([[B[nbi[i, j] - 1] if nbi[i, j] > 0 else 0.0 for j in range(nt)] for i in range(nt)])
bad = [(i, j) for i in range(nt) for j in range(i, nt) if nz[i, j] and cnt[i] * cnt[j] > LIM]
if not bad:
    print(f"split_ljtypes: {src}: {len(idx)} atoms, {nt} LJ types, largest {cnt.max()}: no overflow, nothing to do")
    if dst != src and not check: p.write_parm(dst)
    sys.exit(0)
dE = overflow_error(cnt, nz, bmat)
msg = (f"split_ljtypes: {src}: {len(idx)} atoms, {nt} LJ types: {len(bad)} type pairs overflow pmemd's vdW "
       f"correction (error {dE:+.1f} kcal/mol at cut 9")
if vol > 0: msg += f", pressure {2 * dE / vol * 69476.9:+.0f} bar"
print(msg + ")")
if check: sys.exit(1)

# number of blocks per type: split the type of the worst pair until every pair fits
k = np.ones(nt, np.int64)
def part(t): return -(-cnt[t] // k[t])
while True:
    worst = max(((part(i) * part(j), i, j) for i in range(nt) for j in range(nt) if nz[i, j]), default=(0, 0, 0))
    if worst[0] <= LIM: break
    _, i, j = worst
    k[i if part(i) >= part(j) else j] += 1
orig = list(range(nt)); newidx = idx.copy()
for t in range(nt):
    if k[t] == 1: continue
    blocks = np.array_split(np.where(idx == t + 1)[0], k[t])
    for b in blocks[1:]:
        orig.append(t); newidx[b] = len(orig)
    print(f"  type {t + 1} ({d['AMBER_ATOM_TYPE'][blocks[0][0]]}): {cnt[t]} atoms -> {k[t]} types of "
          f"{', '.join(str(len(b)) for b in blocks)}")
n2 = len(orig)
# new index table: pairs keep the original pair's entry, so 10-12 (negative) pointers stay as they were
ntri = n2 * (n2 + 1) // 2
nbi2 = np.zeros((n2, n2), np.int64); A2 = np.zeros(ntri); B2 = np.zeros(ntri)
for i in range(n2):
    for j in range(i + 1):
        o = nbi[orig[i], orig[j]]
        if o < 0:
            nbi2[i, j] = nbi2[j, i] = o
        else:
            kk = i * (i + 1) // 2 + j
            nbi2[i, j] = nbi2[j, i] = kk + 1; A2[kk] = A[o - 1]; B2[kk] = B[o - 1]
cnt2 = np.bincount(newidx, minlength=n2 + 1)[1:].astype(np.int64)
nz2 = np.array([[nbi2[i, j] > 0 and B2[nbi2[i, j] - 1] != 0 for j in range(n2)] for i in range(n2)])
worst = max(cnt2[i] * cnt2[j] for i in range(n2) for j in range(n2) if nz2[i, j])
assert worst <= LIM, worst
d['POINTERS'][1] = n2
d['ATOM_TYPE_INDEX'] = [int(x) for x in newidx]
d['NONBONDED_PARM_INDEX'] = [int(x) for x in nbi2.ravel()]
d['LENNARD_JONES_ACOEF'] = [float(x) for x in A2]; d['LENNARD_JONES_BCOEF'] = [float(x) for x in B2]
# CHAMBER topologies carry 1-4 LJ tables indexed the same way
for f14 in ('LENNARD_JONES_14_ACOEF', 'LENNARD_JONES_14_BCOEF'):
    if f14 in d:
        old = np.array(d[f14]); new = np.zeros(ntri)
        for i in range(n2):
            for j in range(i + 1):
                o = nbi[orig[i], orig[j]]
                if o > 0: new[i * (i + 1) // 2 + j] = old[o - 1]
        d[f14] = [float(x) for x in new]
p.write_parm(dst)
print(f"  {nt} -> {n2} LJ types; largest count product with a nonzero B now {worst} (limit {LIM}); wrote {dst}")
