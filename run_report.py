#!/usr/bin/env python3
"""run_report.py: how are my optimize_weights_runme.com runs going?  Reads a run directory's own files; writes nothing.

  run_report.py RUN...                       one-screen health summary of each run, with flags worth acting on
  run_report.py history    RUN... [-b 10]    per-block trends: fit, restraints, challenge, weight steps, energy
  run_report.py restraints RUN...            restraint population, weights and challenge, one row per run
  run_report.py atoms      RUN... [--top 20] atoms that keep pegging, get released, or get pushed down
  run_report.py rfactor    RUN... --fobs X   R-work / R-free of the ensemble (avg_N.mtz) against Fobs (gemmi+numpy)

Windows: summary, restraints and atoms use each run's last --last iterations (default 25; --itr A-B for a fixed
window), and the summary compares them with the --last iterations before.  --mean adds an average row to the tables,
--csv prints them comma-separated.  Everything but rfactor needs only the python standard library.

What it reads (all written by optimize_weights_runme.com):
  fofc_Rplot.txt                      itr, R% and map CC of the MD ensemble against the reference (2mFo-DFc) map
  amber_energy_vs_itr.txt             next-to-last column = RESTRAINT energy (flat = weights settled)
  changes_vs_itr.txt                  restraints whose refpoint moved since the previous iteration
  alignment_drift_vs_itr.txt, pressure_vs_itr.txt, quickgeo_vs_itr.txt (inverted chirals, cis peptides)
  restraints_challenge_vs_weight_N.txt  active restraints: challenge kcal (= weight x dist^2), dist, weight, atom
  sorted_mults_N.txt                  each atom's weight multiplier this iteration and its new weight
  release_worst_N.log                 pegged restraints (weight > tootight) released with their neighbours
  amber_N.rst7 / amber_N.out          progress and ns/day
Per-iteration files deleted by cleanup_optimize_runme.com are simply skipped.

Reading the numbers
  R / CC        against the reference map, so they change meaning if the reference changes; use rfactor for Fobs.
  active        restraints with weight above the floor; weights pushed below it drop out of the list.
  challenge     how hard the MD pulls against the restraints, kcal (sum over active restraints).  Falling challenge
                at a fixed restraint count = the MD and the refpoints agree better.
  up% / down%   weight updates at the largest step up (x max_mult) / down.  An atom stepping up at full size
                every iteration is pegged: its weight runs to the release threshold and gets released.
  seeds         pegged restraints released per iteration (each takes its neighbours with it).
  settled       RESTRAINT energy has no trend over the last 10 iterations (the opt2 exit test of the examples).
2026-12-08."""
import sys, os, re, time, math, argparse

WATER = ('HOH', 'WAT')

# ------------------------------------------------------------------ reading
def numbered(d, pattern):
    """sorted N for which d/pattern%N exists"""
    rx = re.compile('^' + r'(\d+)'.join(re.escape(p) for p in pattern.split('%d')) + '$')
    try: names = os.listdir(d)
    except OSError: return []
    return sorted(int(m.group(1)) for m in (rx.match(f) for f in names) if m)

def history(d, fname):
    """itr -> list of fields, from a '<itr> ...' history file (last line for an itr wins)"""
    out = {}
    try:
        with open(os.path.join(d, fname), errors='replace') as f:
            for L in f:
                t = L.replace('%', ' ').replace('(', ' ').replace(')', ' ').split()
                if len(t) > 1 and t[0].lstrip('-').isdigit(): out[int(t[0])] = t[1:]
    except OSError:
        pass
    return out

def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None

def read_challenge(f):
    rows = []
    with open(f, errors='replace') as fh:
        for L in fh:
            t = L.split()
            if len(t) >= 7:
                try: rows.append((float(t[0]), float(t[1]), float(t[2]), t[3], t[4], t[-1]))
                except ValueError: pass
    return rows   # kcal, dist, weight, atom, resn, resnum

def read_mults(f):
    out = []
    with open(f, errors='replace') as fh:
        for L in fh:
            t = L.split()
            if ':' not in t: continue
            j = t.index(':')
            try:
                out.append((t[0], t[1], t[3], t[4], float(t[j + 1]), float(t[j + 3]),
                            float(t[t.index('fofcs:') + 1]) if 'fofcs:' in t else None))
            except (ValueError, IndexError):
                pass
    return out    # name, resn, resnum, residue-in-copy, mult, new weight, Fo-Fc at refpoint

def read_seeds(f):
    seeds, grab = [], False
    with open(f, errors='replace') as fh:
        for L in fh:
            if L.startswith('finding challenged'): grab = True; continue
            if grab and L.startswith(('ATOM', 'HETATM')):
                seeds.append((L[12:16].strip(), L[17:20].strip(), L[22:26].strip()))
            elif grab and 'restraints are too tight' in L:
                break
    return seeds

def mean(v):
    v = [x for x in v if x is not None]
    return sum(v) / len(v) if v else None

def trend_flat(y):
    """the examples' opt2 test: |slope| * sqrt(n) / sd < 0.5 means no trend"""
    n = len(y)
    if n < 3: return None
    xs = range(1, n + 1); sx = sum(xs); sy = sum(y); sxx = sum(x * x for x in xs); sxy = sum(x * e for x, e in zip(xs, y))
    den = n * sxx - sx * sx; sl = (n * sxy - sx * sy) / den if den else 0
    m = sy / n; sd = math.sqrt(max(sum(e * e for e in y) / n - m * m, 0))
    return (abs(sl) * math.sqrt(n) / sd if sd > 0 else 0) < 0.5, sl

# ------------------------------------------------------------------ per-iteration restraint statistics
def itr_stats(d, i, atoms=None):
    """restraint statistics of iteration i (None if its challenge file is gone); fills atoms{} if given"""
    f = os.path.join(d, 'restraints_challenge_vs_weight_%d.txt' % i)
    if not os.path.exists(f): return None
    rows = read_challenge(f)
    P = [r for r in rows if r[4] not in WATER]; W = [r for r in rows if r[4] in WATER]
    s = {'prot': len(P), 'water': len(W),
         'w<0.5': sum(r[2] < 0.5 for r in P), 'w0.5-2': sum(0.5 <= r[2] <= 2 for r in P), 'w>2': sum(r[2] > 2 for r in P),
         'w>9': sum(r[2] > 9 for r in rows),
         'chal_prot': sum(r[0] for r in P), 'chal_wat': sum(r[0] for r in W), 'n>1kcal': sum(r[0] > 1 for r in rows),
         'rms_dA': math.sqrt(sum(r[1] ** 2 for r in P) / len(P)) if P else None,
         'worst': max(rows, key=lambda r: r[0]) if rows else None}
    s['kcal/restr'] = s['chal_prot'] / s['prot'] if s['prot'] else None
    s['up%'] = s['down%'] = None
    g = os.path.join(d, 'sorted_mults_%d.txt' % i)
    copy = {}
    if os.path.exists(g):
        M = read_mults(g); MP = [m for m in M if m[1] not in WATER]
        if MP:
            hi = max(m[4] for m in MP); lo = min(m[4] for m in MP)
            up = lambda m: hi > 1.001 and m[4] >= hi * 0.999
            dn = lambda m: lo < 0.999 and m[4] <= lo * 1.001
            s['up%'] = 100.0 * sum(map(up, MP)) / len(MP); s['down%'] = 100.0 * sum(map(dn, MP)) / len(MP)
            if atoms is not None:
                for m in M:
                    key = (m[0], m[1], m[3]); copy[(m[0], m[1], m[2])] = key
                    a = atoms.setdefault(key, [0, 0, 0, 0.0, 0.0, 0, 0])
                    a[0] += 1; a[1] += up(m); a[2] += dn(m); a[3] += m[5]
                    if m[6] is not None: a[4] += m[6]; a[6] += 1
    s['seeds'] = None
    h = os.path.join(d, 'release_worst_%d.log' % i)
    if os.path.exists(h):
        sd = read_seeds(h); s['seeds'] = len(sd)
        if atoms is not None:
            for x in sd:
                k = copy.get(x)
                if k in atoms: atoms[k][5] += 1
    return s

def window_itrs(d, args, before=False):
    have = numbered(d, 'restraints_challenge_vs_weight_%d.txt') or numbered(d, 'amber_%d.rst7')
    if getattr(args, 'itr', None):
        a, b = map(int, args.itr.split('-'))
        if before: a, b = a - (b - a + 1), a - 1
        return [i for i in have if a <= i <= b]
    n = args.last
    return have[-2 * n:-n] if before else have[-n:]

def avg_stats(d, its, atoms=None):
    S = [s for s in (itr_stats(d, i, atoms) for i in its) if s]
    if not S: return None
    out = {k: mean([s[k] for s in S]) for k in S[0] if k != 'worst'}
    out['n'] = len(S)
    return out

# ------------------------------------------------------------------ output
def label(d):
    return os.path.basename(os.path.abspath(d))

def span(w):
    return '%d-%d' % (w[0], w[-1]) if w else '-'

def table(head, rows, fmts, args):
    if getattr(args, 'mean', False) and len(rows) > 1:
        cols = list(zip(*[r[2:] for r in rows]))
        rows = rows + [['mean (%d runs)' % len(rows), ''] + [mean(c) for c in cols]]
    if getattr(args, 'csv', False):
        print(','.join(head))
        for r in rows: print(','.join([r[0], r[1]] + ['' if v is None else '%g' % v for v in r[2:]]))
        return
    cells = [[r[0], r[1]] + [(f % v) if v is not None else '-' for f, v in zip(fmts, r[2:])] for r in rows]
    ws = [max(len(h), *(len(c[k]) for c in cells)) for k, h in enumerate(head)]
    line = lambda c: '  '.join((x.ljust(w) if k < 2 else x.rjust(w)) for k, (x, w) in enumerate(zip(c, ws)))
    print(line(head))
    for r, c in zip(rows, cells):
        if r[0].startswith('mean ('): print('-' * (sum(ws) + 2 * len(ws)))
        print(line(c))

def progress(d):
    its = numbered(d, 'amber_%d.rst7'); last = its[-1] if its else None
    mins = None
    if len(its) >= 3:
        t = [os.path.getmtime(os.path.join(d, 'amber_%d.rst7' % i)) for i in its[-7:]]
        mins = (t[-1] - t[0]) / (len(t) - 1) / 60
    ns = None
    if last is not None:
        try:
            with open(os.path.join(d, 'amber_%d.out' % last), errors='replace') as f:
                for L in f:
                    if 'ns/day' in L: ns = fnum(L.split()[3])
        except (OSError, IndexError):
            pass
    try: newest = max(os.path.getmtime(os.path.join(d, f)) for f in os.listdir(d))
    except (OSError, ValueError): newest = 0
    flags = [f for f in ('exit', 'stop') if os.path.exists(os.path.join(d, f))]
    return last, mins, ns, (time.time() - newest) / 60, flags

# ------------------------------------------------------------------ summary
def cmd_summary(args):
    for d in args.runs:
        if not os.path.isdir(d): print('%s: not a directory\n' % d); continue
        last, mins, ns, idle, flags = progress(d)
        head = '%s   itr %s' % (label(d), last if last is not None else '-')
        if mins: head += ', %.1f min/itr' % mins
        if ns: head += ', %.0f ns/day' % ns
        head += ', last write %s ago' % ('%.0f min' % idle if idle < 120 else '%.1f h' % (idle / 60))
        if flags: head += '   [%s file present: stops after this iteration]' % '/'.join(flags)
        print(head)
        notes = []
        if mins and idle > 3 * mins and not flags and idle < 7 * 24 * 60:
            notes.append('idle %s (%.0f iterations\' time): finished, stopped, or stuck? see its log' % ('%.0f min' % idle if idle < 120 else '%.1f h' % (idle / 60), idle / mins))
        w = window_itrs(d, args); w0 = window_itrs(d, args, before=True)
        lab = 'itr %s' % span(w) + (' vs %s' % span(w0) if w0 else '')
        # fit to the reference map
        R = history(d, 'fofc_Rplot.txt')
        r1 = mean([fnum(R[i][0]) for i in w if i in R]); c1 = mean([fnum(R[i][3]) for i in w if i in R and len(R[i]) > 3])
        r0 = mean([fnum(R[i][0]) for i in w0 if i in R]); c0 = mean([fnum(R[i][3]) for i in w0 if i in R and len(R[i]) > 3])
        if r1 is not None:
            s = '  fit to reference   R %.2f%%' % r1 + (' (%+.2f)' % (r1 - r0) if r0 is not None else '')
            if c1 is not None: s += '   map CC %.3f' % c1 + (' (%+.3f)' % (c1 - c0) if c0 is not None else '')
            print(s + '      ' + lab)
            if r0 is not None and r1 - r0 > 0.5: notes.append('R against the reference rose %.2f points between the windows' % (r1 - r0))
        # restraints
        atoms = {}
        S1 = avg_stats(d, w, atoms); S0 = avg_stats(d, w0)
        if S1:
            dd = lambda k, f: (' (%s)' % (f % (S1[k] - S0[k])) if S0 and S0.get(k) is not None and S1.get(k) is not None else '')
            print('  restraints         %.0f protein%s + %.0f water active;  weights: %.0f below 0.5, %.0f at 0.5-2, %.0f above 2, %.0f pegged (>9)'
                  % (S1['prot'], dd('prot', '%+.0f'), S1['water'], S1['w<0.5'], S1['w0.5-2'], S1['w>2'], S1['w>9']))
            print('  challenge          %.1f kcal protein%s, %.1f water;  %.3f kcal per restraint;  rms distance %.3f A%s'
                  % (S1['chal_prot'], dd('chal_prot', '%+.1f'), S1['chal_wat'], S1['kcal/restr'] or 0, S1['rms_dA'] or 0, dd('rms_dA', '%+.3f')))
            ws = '  weight updates     '
            if S1['up%'] is not None: ws += '%.1f%% at the full step up, %.1f%% down;  ' % (S1['up%'], S1['down%'])
            if S1['seeds'] is not None: ws += '%.2f releases per itr' % S1['seeds']
            print(ws)
        C = history(d, 'changes_vs_itr.txt')
        ch = mean([fnum(C[i][0]) for i in w if i in C]); pr = mean([fnum(C[i][1]) for i in w if i in C])
        E = history(d, 'amber_energy_vs_itr.txt')
        ek = sorted(E)[-10:]; ey = [fnum(E[i][-2]) for i in ek if len(E[i]) >= 2 and fnum(E[i][-2]) is not None]
        tf = trend_flat(ey)
        s = '  convergence        '
        if ch is not None: s += '%.0f of %.0f protein refpoints moved per itr;  ' % (ch, pr or 0)
        if tf is not None:
            s += 'RESTRAINT energy %s over the last %d itr (%.1f kcal, %+.2f/itr)' % ('flat: weights settled' if tf[0] else 'still trending', len(ey), ey[-1], tf[1])
        if s.strip() != 'convergence': print(s)
        G = history(d, 'quickgeo_vs_itr.txt'); D = history(d, 'alignment_drift_vs_itr.txt'); Pr = history(d, 'pressure_vs_itr.txt')
        s = '  stability          '
        if G:
            g = G[max(G)]; ninv, ncis = fnum(g[0]), fnum(g[1])
            s += '%d inverted chiral, %d cis peptides (itr %d);  ' % (ninv or 0, ncis or 0, max(G))
            if (ninv or 0) > 0 or (ncis or 0) > 0: notes.append('geometry: %d inverted chiral centres, %d cis peptides at itr %d (quickgeo_vs_itr.txt)' % (ninv or 0, ncis or 0, max(G)))
        dr = mean([fnum(D[i][-1]) for i in w if i in D])
        if dr is not None: s += 'drift %.3f A/itr;  ' % dr
        pm = mean([fnum(Pr[i][2]) for i in w if i in Pr and len(Pr[i]) > 2])
        if pm is not None: s += 'pressure %.0f bar' % pm
        if s.strip() != 'stability': print(s)
        # atoms worth a look
        if atoms:
            nmax = max(a[0] for a in atoms.values())
            peg = sorted(((k, a) for k, a in atoms.items() if a[0] >= nmax / 2 and a[1] > 0.5 * a[0]), key=lambda x: -x[1][1])
            if peg:
                notes.append('%d atom kind(s) step up at full size in over half their updates (pegging), e.g. %s'
                             % (len(peg), ', '.join('%s %s %s (%.0f%%, %d releases)' % (k[0], k[1], k[2], 100.0 * a[1] / a[0], a[5]) for k, a in peg[:4])))
        for n in notes: print('  >> ' + n)
        print()

# ------------------------------------------------------------------ history
def cmd_history(args):
    for d in args.runs:
        R = history(d, 'fofc_Rplot.txt'); E = history(d, 'amber_energy_vs_itr.txt'); C = history(d, 'changes_vs_itr.txt')
        its = sorted(set(numbered(d, 'restraints_challenge_vs_weight_%d.txt')) | set(R))
        if not its: print('%s: no iterations yet\n' % d); continue
        print(label(d))
        rows = []
        for b0 in range(its[0] - its[0] % args.block, its[-1] + 1, args.block):
            blk = [i for i in its if b0 <= i < b0 + args.block]
            if not blk: continue
            S = avg_stats(d, blk) or {}
            rows.append([span(blk), '', mean([fnum(R[i][0]) for i in blk if i in R]),
                         mean([fnum(R[i][3]) for i in blk if i in R and len(R[i]) > 3]),
                         S.get('prot'), S.get('w>2'), S.get('chal_prot'), S.get('kcal/restr'), S.get('rms_dA'),
                         S.get('up%'), S.get('down%'), S.get('seeds'), mean([fnum(C[i][0]) for i in blk if i in C]),
                         mean([fnum(E[i][-2]) for i in blk if i in E and len(E[i]) >= 2])])
        table(['itr', '', 'R%', 'CC', 'active', 'w>2', 'chal', 'kcal/r', 'rms_dA', 'up%', 'down%', 'seeds', 'moved', 'E_restr'],
              rows, ['%.2f', '%.3f', '%.0f', '%.0f', '%.1f', '%.3f', '%.3f', '%.1f', '%.1f', '%.2f', '%.0f', '%.0f'], args)
        print()
    print('Block means.  R%/CC: against the reference map.  active: protein restraints above the weight floor; w>2: of those,\n'
          'weight above 2.  chal: protein challenge kcal; kcal/r per restraint.  up%/down%: weight updates at the full step.\n'
          'seeds: releases per itr.  moved: protein refpoints moved per itr.  E_restr: AMBER RESTRAINT energy.')

# ------------------------------------------------------------------ restraints
def cmd_restraints(args):
    rows = []
    for d in args.runs:
        w = window_itrs(d, args); S = avg_stats(d, w) or {}
        rows.append([label(d), span(w)] + [S.get(k) for k in ('prot', 'water', 'w<0.5', 'w0.5-2', 'w>2', 'w>9', 'chal_prot',
                                                            'chal_wat', 'kcal/restr', 'n>1kcal', 'rms_dA', 'up%', 'down%', 'seeds')])
    table(['run', 'itr', 'prot', 'water', 'w<0.5', 'w0.5-2', 'w>2', 'w>9', 'chal_prot', 'chal_wat', 'kcal/r', 'n>1kcal',
           'rms_dA', 'up%', 'down%', 'seeds'], rows,
          ['%.0f'] * 6 + ['%.1f', '%.1f', '%.3f', '%.1f', '%.3f', '%.1f', '%.1f', '%.2f'], args)
    if not args.csv:
        print('\nMeans per iteration.  prot/water: active restraints; w<0.5 .. w>2: protein restraints by weight; w>9: pegged.\n'
              'chal: challenge kcal (weight x dist^2); kcal/r: per protein restraint; n>1kcal: restraints above 1 kcal;\n'
              'rms_dA: protein restraint distance; up%/down%: full-step weight updates; seeds: releases per itr.')

# ------------------------------------------------------------------ atoms
def cmd_atoms(args):
    atoms = {}; n = 0
    for d in args.runs:
        for i in window_itrs(d, args):
            n += itr_stats(d, i, atoms) is not None
    if not args.water: atoms = {k: a for k, a in atoms.items() if k[1] not in WATER}
    if not atoms: print('no sorted_mults_N.txt files in the window'); return
    minu = args.min_updates if args.min_updates is not None else max(a[0] for a in atoms.values()) // 2
    atoms = {k: a for k, a in atoms.items() if a[0] >= max(minu, 1)}
    key = {'seeds': lambda x: (-x[1][5], -x[1][1] / x[1][0]), 'up': lambda x: (-x[1][1] / x[1][0], -x[1][5]),
           'down': lambda x: (-x[1][2] / x[1][0], -x[1][5]), 'weight': lambda x: -x[1][3] / x[1][0]}[args.sort]
    rows = [['%s %s %s' % k, '', a[0], 100.0 * a[1] / a[0], 100.0 * a[2] / a[0], a[3] / a[0],
             a[4] / a[6] if a[6] else None, a[5]] for k, a in sorted(atoms.items(), key=key)[:args.top]]
    print('%d run-iterations; atoms pooled over symmetry copies (name, residue, residue number within the copy)\n' % n)
    table(['atom', '', 'updates', 'up%', 'down%', 'mean_w', 'fofc', 'seeds'], rows,
          ['%d', '%.1f', '%.1f', '%.2f', '%.2f', '%d'], argparse.Namespace(csv=args.csv))
    if not args.csv:
        print('\nupdates: weight updates seen; up%/down%: at the full step; mean_w: mean new weight; fofc: mean Fo-Fc sigma at the\n'
              'refpoint (+ = density the MD leaves empty, - = MD atoms where the data has none); seeds: times released.\n'
              'Sorted by --sort ' + args.sort + '; atoms with fewer than %d updates left out (--min-updates).' % minu)

# ------------------------------------------------------------------ rfactor
def cmd_rfactor(args):
    try:
        import gemmi, numpy as np
    except ImportError:
        sys.exit('run_report.py rfactor needs the gemmi and numpy python modules (e.g. a phenix or ccp4 python)')
    m = gemmi.read_mtz_file(args.fobs)
    Fcols = [c.label for c in m.columns if c.type == 'F']
    flab = args.F or next((c for c in ('F-obs-filtered', 'FP', 'F-obs', 'FOBS', 'F') if c in Fcols), None)
    ilab = args.free or next((c.label for c in m.columns if c.type == 'I' and 'free' in c.label.lower()), None)
    if not flab or not ilab: sys.exit('cannot pick the F / free-flag columns of %s: give --F and --free' % args.fobs)
    h = np.array(m.make_miller_array()); fo = np.array(m.column_with_label(flab), float); fl = np.array(m.column_with_label(ilab), float)
    ok = ~np.isnan(fo) & ~np.isnan(fl); h, fo, fl = h[ok], fo[ok], fl[ok]
    if args.free_value is not None: fv = args.free_value
    else:
        v, c = np.unique(fl, return_counts=True); fv = v[np.argmin(c)] if len(v) == 2 else 0.0
    free = fl == fv; obs = {tuple(x): k for k, x in enumerate(h)}
    rc = m.cell.reciprocal(); H = h.astype(float)
    S = np.column_stack([(H[:, 0] * rc.a) ** 2, (H[:, 1] * rc.b) ** 2, (H[:, 2] * rc.c) ** 2]) / 4
    def score(F):
        fc = np.abs(F); w = ~free & (fc > 0) & (fo > 0)
        A = np.column_stack([np.ones(w.sum()), -S[w]]); x = np.linalg.lstsq(A, np.log(fo[w] / fc[w]), rcond=None)[0]
        g = np.exp(-S @ x[1:]) * fc; g *= np.sum(fo[w] * g[w]) / np.sum(g[w] ** 2)
        R = lambda s: float(np.sum(np.abs(fo[s] - g[s])) / np.sum(fo[s]))
        return R(~free), R(free)
    def load(f):
        t = gemmi.read_mtz_file(f); hh = np.array(t.make_miller_array())
        F = np.array(t.column_with_label('FCavg'), float) * np.exp(1j * np.radians(np.array(t.column_with_label('PHICavg'), float)))
        out = np.zeros(len(fo), complex)
        for j, x in enumerate(map(tuple, hh)):
            k = obs.get(x)
            if k is not None: out[k] = F[j]
        return out
    rows = []
    for d in args.runs:
        have = numbered(d, 'avg_%d.mtz')
        if args.itr:
            a, b = map(int, args.itr.split('-')); w = [i for i in have if a <= i <= b]
        else: w = have[-args.last:]
        if not w: rows.append([label(d), '-', 0, None, None, None, None]); continue
        Fs = [load(os.path.join(d, 'avg_%d.mtz' % i)) for i in w]
        r = [score(F) for F in Fs]; ra = score(np.mean(Fs, axis=0))
        rows.append([label(d), span(w), len(w), mean([x[0] for x in r]), mean([x[1] for x in r]), ra[0], ra[1]])
    table(['run', 'itr', 'n', 'Rwork_itr', 'Rfree_itr', 'Rwork_avg', 'Rfree_avg'], rows, ['%d'] + ['%.4f'] * 4, args)
    if not args.csv:
        print('\nFobs %s  F=%s  test set: %s == %g (%d of %d).\n_itr: mean over single iterations; _avg: the window\'s mean '
              'Fcalc scored once.\nScale k*exp(-anisotropic B) fitted on the work set; no bulk-solvent model (the solvent is '
              'explicit).  avg_N.mtz and\nFobs must share the space group and cell.' % (args.fobs, flab, ilab, fv, free.sum(), len(free)))

# ------------------------------------------------------------------ main
def main():
    cmds = ('summary', 'history', 'restraints', 'atoms', 'rfactor')
    argv = sys.argv[1:]
    if argv and argv[0] not in cmds and argv[0] not in ('-h', '--help'): argv = ['summary'] + argv
    ap = argparse.ArgumentParser(prog='run_report.py', description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd')
    def common(p, csv=True):
        p.add_argument('runs', nargs='+', help='run directories')
        p.add_argument('--itr', help='window A-B instead of each run\'s last --last iterations')
        p.add_argument('--last', type=int, default=25, help='iterations in the window (default 25)')
        if csv:
            p.add_argument('--mean', action='store_true', help='add a row averaging the runs')
            p.add_argument('--csv', action='store_true', help='comma-separated output')
        return p
    common(sub.add_parser('summary', help='health summary (the default)'), csv=False)
    p = common(sub.add_parser('history', help='per-block trends')); p.add_argument('-b', '--block', type=int, default=10, help='iterations per row (default 10)')
    common(sub.add_parser('restraints', help='restraint statistics, one row per run'))
    p = common(sub.add_parser('atoms', help='pegging / release / push-down ranking'))
    p.add_argument('--top', type=int, default=20); p.add_argument('--sort', choices=['seeds', 'up', 'down', 'weight'], default='seeds')
    p.add_argument('--water', action='store_true', help='include waters'); p.add_argument('--min-updates', type=int)
    p = common(sub.add_parser('rfactor', help='R against Fobs (needs gemmi, numpy)'))
    p.add_argument('--fobs', required=True, help='mtz with Fobs and free flags, same space group as avg_N.mtz')
    p.add_argument('--F'); p.add_argument('--free'); p.add_argument('--free-value', type=float)
    a = ap.parse_args(argv)
    if not a.cmd: ap.print_help(); return 1
    {'summary': cmd_summary, 'history': cmd_history, 'restraints': cmd_restraints, 'atoms': cmd_atoms, 'rfactor': cmd_rfactor}[a.cmd](a)

if __name__ == '__main__':
    try: sys.exit(main())
    except BrokenPipeError: pass
