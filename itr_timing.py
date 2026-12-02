#!/usr/bin/env python3
# How much of each optimize_weights iteration is MD (GPU) and how much is everything else (map, R, restraint
# update: CPU), from the files a run directory already has.  Use it to decide how many runs to put on each GPU.
#
# An iteration's MD is one pmemd call per stage (amber_N_settle, amber_N_equi, amber_N, and the barometer probe),
# each a separate job (e.g. its own srun), so the GPU is held only while a stage runs and is free during the CPU
# part.  With a GPU duty d (MD time / iteration time) one GPU can carry about 1/d runs before the runs start to wait
# on each other; e.g. a 1aho unit cell (6,800 atoms) measured d = 0.5-0.65 (180-200 s of MD in a 300-330 s
# iteration), so 7 runs kept ~4 GPUs busy.  If the GPUs are a shared queue, submit the extra runs' stages at lower
# priority (SLURM: srun --nice=N in compute_settings.sourceme) so they only fill gaps.
#
# Iteration time = interval between successive amber_N.nc files (written when the production stage ends); MD time =
# the "Total wall time" lines of that iteration's pmemd outputs (includes pmemd start-up, not queue waits); CPU =
# the rest (includes any wait for a GPU).
#
# usage: itr_timing.py [-n 10] rundir [rundir ...]     (stdlib only)
import sys, os, re, glob

def wall(f):
    try:
        with open(f, errors='replace') as fh:
            for line in fh:
                if 'Total wall time' in line:
                    return float(line.split()[4])
    except OSError:
        pass
    return None

def main(argv):
    n = 10
    if len(argv) > 2 and argv[1] == '-n':
        n = int(argv[2]); argv = argv[:1] + argv[3:]
    if len(argv) < 2:
        print(__doc__ or open(__file__).read().split('import sys')[0]); return 1
    print('%-34s %5s %7s %7s %7s %6s %7s' % ('run', 'itr', 'itr_s', 'md_s', 'cpu_s', 'gpu%', 'runs/GPU'))
    for d in argv[1:]:
        itrs = sorted(int(m.group(1)) for f in glob.glob(os.path.join(d, 'amber_*.nc'))
                      for m in [re.search(r'amber_(\d+)\.nc$', f)] if m)
        itrs = [i for i in itrs if i > 0][-(n + 1):]
        if len(itrs) < 2:
            print('%-34s   fewer than 2 finished iterations' % os.path.basename(d.rstrip('/'))); continue
        t = [os.path.getmtime(os.path.join(d, 'amber_%d.nc' % i)) for i in itrs]
        dt = (t[-1] - t[0]) / (len(itrs) - 1)
        md = []
        for i in itrs[1:]:
            w = [wall(os.path.join(d, f % i)) for f in ('amber_%d_settle.out', 'amber_%d_equi.out', 'amber_%d.out',
                                                         'barometer_%d.out')]
            md.append(sum(x for x in w if x))
        md = sum(md) / len(md)
        print('%-34s %5d %7.0f %7.0f %7.0f %5.0f%% %7.1f' % (os.path.basename(d.rstrip('/')), itrs[-1], dt, md,
                                                             dt - md, 100 * md / dt, dt / md if md else 0))
    return 0

if __name__ == '__main__':
    sys.exit(main(sys.argv))
