#!/usr/bin/env python3
"""Row 172: detrended (quadratic) RMS of on-fault h-shear / v-shear / normal
stress in late-time windows, per station, for N run directories.

usage: rms_windows.py LABEL=RUNDIR [LABEL=RUNDIR ...]
Station files are SCEC format: t, h-slip, h-slip-rate, h-shear, v-slip,
v-slip-rate, v-shear, normal (columns 0,3,6,7 used), stress in MPa.
Prints one CSV (stdout): run,station,window,h_shear,v_shear,normal (MPa).
"""
import sys, os
import numpy as np

STATIONS = ['000dp030', '000dp060', '040dp030', '040dp060', '080dp030', '080dp060', '000dp120']
WINDOWS = [(10.5, 13.0), (13.0, 17.0), (17.0, 22.0)]

def rms_detrended(t, y):
    c = np.polyfit(t - t.mean(), y, 2)
    r = y - np.polyval(c, t - t.mean())
    return float(np.sqrt(np.mean(r * r)))

def load(p):
    rows = []
    for line in open(p):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        try:
            rows.append([float(x) for x in f])
        except ValueError:
            continue  # the column-label line
    if not rows:
        sys.exit('%s: no numeric rows' % p)
    return np.array(rows)

def main(args):
    print('run,station,window_s,h_shear_MPa,v_shear_MPa,normal_MPa,nsamples')
    for a in args:
        label, d = a.split('=', 1)
        for s in STATIONS:
            p = os.path.join(d, 'faultst%s.txt' % s)
            a_ = load(p)
            for lo, hi in WINDOWS:
                m = (a_[:, 0] >= lo) & (a_[:, 0] <= hi)
                if m.sum() < 20:
                    sys.exit('%s: only %d samples in %s-%s' % (p, m.sum(), lo, hi))
                t = a_[m, 0]
                v = [rms_detrended(t, a_[m, c]) for c in (3, 6, 7)]
                print('%s,%s,%g-%g,%.4f,%.4f,%.4f,%d' % (label, s, lo, hi, v[0], v[1], v[2], m.sum()))

if __name__ == '__main__':
    main(sys.argv[1:])
