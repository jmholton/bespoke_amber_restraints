"""R between Fcalc sets of one run (2026-11-28; user: "R between Fcalc maps, not R to real data ... does the final
quarter have ~1% R vs the third quarter?").  avg_N.mtz = phased average Fcalc (FCavg, PHICavg) of iteration N's 0.5 ns
(25 frames), absolute scale.  A block = phased mean of k consecutive iterations (k=2: a 1 ns map).
R(A,B) = sum | |A|-|B| | / sum (|A|+|B|)/2, no scaling, all reflections to 0.97 A; reported as a fraction.
usage: fc_R.py rundir [first=100] [last=199]"""
import sys, os, numpy as np, gemmi
d = sys.argv[1]; i0 = int(sys.argv[2]) if len(sys.argv) > 2 else 100; i1 = int(sys.argv[3]) if len(sys.argv) > 3 else 199
hkl0 = None; F = {}
def load(i):
    m = gemmi.read_mtz_file(os.path.join(d, 'avg_%d.mtz' % i))
    global hkl0
    h = np.array(m.make_miller_array())
    a = np.array(m.column_with_label('FCavg'), float); p = np.radians(np.array(m.column_with_label('PHICavg'), float))
    if hkl0 is None: hkl0 = h
    assert h.shape == hkl0.shape and (h == hkl0).all(), i
    return a * np.exp(1j * p)
n = i1 - i0 + 1; Q = n // 2
for i in range(i0, i1 + 1): F[i] = load(i)
blk = lambda s, k: np.mean([F[i] for i in range(s, s + k)], axis=0)
def R(a, b): a, b = np.abs(a), np.abs(b); return np.abs(a - b).sum() / ((a + b) / 2).sum()
name = os.path.basename(os.path.abspath(d)).replace('ff19_opc_', '')
out = ['%-12s itr %d-%d' % (name, i0, i1)]
# adjacent blocks of k iterations
row = []
for k in (1, 2, 4, 8, 16, 25, Q):
    rs = [R(blk(s, k), blk(s + k, k)) for s in range(i0, i1 - 2 * k + 2, k)]
    row.append('k%d %.4f' % (k, np.mean(rs)))
out.append('  adjacent blocks of k itr: ' + '  '.join(row))
# first half vs second half (Q iterations each), vs interleaved halves (odd/even itr: same span, so drift cancels)
h1, h2 = blk(i0, Q), blk(i0 + Q, Q)
ev = np.mean([F[i] for i in range(i0, i0 + 2 * Q, 2)], axis=0); od = np.mean([F[i] for i in range(i0 + 1, i0 + 2 * Q, 2)], axis=0)
out.append('  halves (%d itr each): first vs second %.4f   interleaved odd vs even %.4f' % (Q, R(h1, h2), R(ev, od)))
cell = gemmi.read_mtz_file(os.path.join(d, 'avg_%d.mtz' % i0)).cell
dh = np.array([cell.calculate_d(list(map(int, x))) for x in hkl0])
sh = [(99, 3.0), (3.0, 1.5), (1.5, 1.2), (1.2, 0.9)]
out.append('  halves by resolution (first vs second | odd vs even): ' + '  '.join(
    '%.1f-%.1fA %.4f|%.4f' % (lo if lo < 99 else dh.max(), hi, R(h1[(dh <= lo) & (dh > hi)], h2[(dh <= lo) & (dh > hi)]),
                             R(ev[(dh <= lo) & (dh > hi)], od[(dh <= lo) & (dh > hi)])) for lo, hi in sh))
# lag dependence for 25-itr blocks
if n >= 100:
    b = [blk(s, 25) for s in range(i0, i0 + 25 * (n // 25), 25)]
    lags = {L: np.mean([R(b[j], b[j + L]) for j in range(len(b) - L)]) for L in range(1, len(b))}
    out.append('  25-itr blocks vs lag (in blocks): ' + '  '.join('%d: %.4f' % (L, v) for L, v in lags.items()))
print('\n'.join(out))
