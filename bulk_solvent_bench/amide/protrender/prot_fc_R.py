"""Protein vs solvent share of the quarter-to-quarter Fcalc drift in s68_DD (2026-11-28).
full_N.mtz / prot_N.mtz from render.sh (same frames, same alignment); solvent = full - prot (structure factors add).
R(A,B) = sum||A|-|B|| / sum(|A|+|B|)/2 (amplitude R of a component against itself, fraction).
Vector shares: sum|dX| / sum|F_full| for X = full, prot, solvent, where dX = X(Q4) - X(Q3) (complex)."""
import numpy as np, gemmi, os, sys
# settings (environment variables; see compute_settings.sourceme.template):
AMBER_WORK = os.environ.get("AMBER_WORK") or os.getcwd()
W = AMBER_WORK + '/amide/protrender'; D = AMBER_WORK + '/1aho_hurry_test/ff19_opc_s68_DD'
i0, i1 = 100, 199
def L(f):
    m = gemmi.read_mtz_file(f)
    return np.array(m.column_with_label('FCavg'), float) * np.exp(1j * np.radians(np.array(m.column_with_label('PHICavg'), float))), m
full, prot = {}, {}; worst = 0
for i in range(i0, i1 + 1):
    full[i], m = L('%s/full_%d.mtz' % (W, i)); prot[i], _ = L('%s/prot_%d.mtz' % (W, i))
    a, _ = L('%s/avg_%d.mtz' % (D, i)); worst = max(worst, np.abs(a - full[i]).sum() / np.abs(a).sum())
print('check: full re-render vs pipeline avg_N.mtz, worst vector |dF|/|F| over itr %d-%d: %.2e' % (i0, i1, worst))
cell = m.cell; hkl = np.array(m.make_miller_array()); dh = np.array([cell.calculate_d(list(map(int, x))) for x in hkl])
R = lambda a, b: np.abs(np.abs(a) - np.abs(b)).sum() / ((np.abs(a) + np.abs(b)) / 2).sum()
comp = {'full': full, 'prot': prot, 'solv': {i: full[i] - prot[i] for i in full}}
blk = lambda X, s, k: np.mean([X[i] for i in range(s, s + k)], axis=0)
Q = 50
print('\nmean |F| share: protein %.3f  solvent %.3f (of sum|F_full|, itr 100-199 mean)' % (
    np.abs(blk(prot, i0, 100)).sum() / np.abs(blk(full, i0, 100)).sum(),
    np.abs(blk(comp['solv'], i0, 100)).sum() / np.abs(blk(full, i0, 100)).sum()))
print('\n%-5s %12s %12s %10s %10s   adjacent k-blocks k1 k2 k4 k8 k16 k25' % ('', 'Q3vsQ4 R', 'odd/even R', 'vec dQ', 'vec odd/ev'))
Ffull = np.abs(blk(full, i0, 100)).sum()
for c, X in comp.items():
    a, b = blk(X, i0, Q), blk(X, i0 + Q, Q)
    ev = np.mean([X[i] for i in range(i0, i1 + 1, 2)], axis=0); od = np.mean([X[i] for i in range(i0 + 1, i1 + 1, 2)], axis=0)
    ks = '  '.join('%.4f' % np.mean([R(blk(X, s, k), blk(X, s + k, k)) for s in range(i0, i1 - 2 * k + 2, k)]) for k in (1, 2, 4, 8, 16, 25))
    print('%-5s %12.4f %12.4f %10.4f %10.4f   %s' % (c, R(a, b), R(ev, od), np.abs(b - a).sum() / Ffull, np.abs(od - ev).sum() / Ffull, ks))
print('  (vec = sum|X(Q4)-X(Q3)| / sum|F_full|: each component\'s share of the change in the total)')
print('\nby resolution, Q3 vs Q4:  amplitude R of component | vector share of total change')
for lo, hi in [(99, 3.0), (3.0, 1.5), (1.5, 1.2), (1.2, 0.9)]:
    s = (dh <= lo) & (dh > hi); row = []
    Fs = np.abs(blk(full, i0, 100)[s]).sum()
    for c, X in comp.items():
        a, b = blk(X, i0, Q)[s], blk(X, i0 + Q, Q)[s]; row.append('%s %.4f|%.4f' % (c, R(a, b), np.abs(b - a).sum() / Fs))
    print('  %5.1f-%.1f A  ' % (min(lo, dh.max()), hi) + '   '.join(row))
# lag dependence, 25-itr blocks
print('\n25-itr blocks, R vs lag (12.5 ns per block):')
for c, X in comp.items():
    b = [blk(X, s, 25) for s in range(i0, i1 + 1, 25)]
    print('  %-5s ' % c + '  '.join('lag %d: %.4f' % (L_, np.mean([R(b[j], b[j + L_]) for j in range(len(b) - L_)])) for L_ in (1, 2, 3)))
