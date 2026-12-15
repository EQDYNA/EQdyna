#! /usr/bin/env python3
"""
Regression guard: rule 17a / board row 171 -- every absorbing model edge is at
least 20 km from the nearest fault edge (scripts/lib.py modelEdgeClearance, the
ONE helper that scripts/case.setup's precheck also calls).

Checks:
  1. Hand-computed distances on a synthetic planar and a synthetic dipping
     model (dipping fault: horizontal projection, i.e. its whole y extent).
  2. 19.9 km on any one of the five edges fails and the alert names that edge,
     its distance in km, the 20 km floor and the par. value that reaches it;
     20.0 km passes (tolerance, not float equality); NaN fails.
  3. A multi-fault model takes the extreme over every fault.
  4. case.setup, enforcing: exits non-zero and generates nothing on a
     below-floor case; report-only: prints the ALERT and carries on; enforcing
     on an enlarged case passes. (Enforcing is reached by patching the constant
     in a COPY of lib.py in a scratch case dir; there is no override flag.)
  5. Every case in testNameList.nameList: load its par (a load failure FAILS,
     never skips), print the per-case table. Report-only while
     lib.ENFORCE_MODEL_EDGE_CLEARANCE is False; fails on any below-floor case
     once it is True.
"""
import json
import math
import os
import subprocess
import sys
import tempfile
from types import SimpleNamespace

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

import lib  # noqa: E402
import testNameList  # noqa: E402

KM = 1.0e3
EDGES = ['x low', 'x high', 'y low', 'y high', 'z low']
# Attributes the helper reads, dumped by a child process per case.
PAR_ATTRS = ['xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'ntotft', 'dip',
             'fxmin', 'fxmax', 'fymin', 'fymax', 'fzmin', 'fzmax', 'faultgeom']
CHILD = r'''
import json
from user_defined_params import par
out = {}
for a in %r:
    v = getattr(par, a, None)
    if a == 'faultgeom' and v is not None:
        v = [[float(t) for t in box] for box in v]
    elif v is not None:
        v = float(v)
    out[a] = v
print('EDGEPAR ' + json.dumps(out))
''' % (PAR_ATTRS,)


def synth(margins_km, dip=90.0, fz_km=-15.0, fy=(0.0, 0.0), faultgeom=None, ntotft=1):
    """Fault x -15..15 km, depth fz_km..0; model edges placed margins_km
    (xlow, xhigh, ylow, yhigh, zlow) from the (projected) fault."""
    fymin, fymax = fy
    if abs(dip - 90.0) > 1e-9:
        fymax = max(fymax, fymin + (-fz_km * KM) / math.tan(math.radians(dip)))
    xl, xh, yl, yh, zl = margins_km
    return SimpleNamespace(
        dip=dip, ntotft=ntotft, faultgeom=faultgeom,
        fxmin=-15 * KM, fxmax=15 * KM, fymin=fy[0], fymax=fy[1],
        fzmin=fz_km * KM, fzmax=0.0,
        xmin=-15 * KM - xl * KM, xmax=15 * KM + xh * KM,
        ymin=fymin - yl * KM, ymax=fymax + yh * KM,
        zmin=fz_km * KM - zl * KM, zmax=0.0)


def dist(par):
    return {e['edge'].split(' (')[0]: e['distance_m'] / KM for e in lib.modelEdgeClearance(par)}


def check_planar_distances_by_hand():
    d = dist(synth((7, 8, 9, 10, 11)))
    want = {'x low': 7, 'x high': 8, 'y low': 9, 'y high': 10, 'z low': 11}
    for k, v in want.items():
        assert abs(d[k] - v) < 1e-9, 'planar %s: got %r km, want %r km' % (k, d[k], v)


def check_dipping_uses_whole_y_extent():
    # dip 30, depth 10 km: horizontal projection 10/tan(30) = 17.3205 km toward
    # y+. par.fymax is left at 0 (as test.tpv10 does), so the helper must
    # derive the extent from dip, not read fymax.
    p = synth((20, 20, 20, 20, 20), dip=30.0, fz_km=-10.0)
    p.fymax = 0.0
    p.ymax = 17.320508075688775 * KM + 20 * KM   # model edge placed 20 km past the projection
    d = dist(p)
    assert abs(d['y high'] - 20.0) < 1e-6, 'dipping y high: %r km, want 20' % d['y high']
    assert abs(d['y low'] - 20.0) < 1e-6, 'dipping y low: %r km, want 20' % d['y low']


def check_negative_dip_tilts_to_y_minus():
    p = synth((20, 20, 20, 20, 20), dip=-30.0, fz_km=-10.0)
    p.ymin = -17.320508075688775 * KM - 20 * KM
    p.ymax = 20 * KM
    d = dist(p)
    assert abs(d['y low'] - 20.0) < 1e-6 and abs(d['y high'] - 20.0) < 1e-6, \
        'negative dip: y low/high %r/%r km, want 20/20' % (d['y low'], d['y high'])


def check_each_edge_at_19_9_fails_naming_it():
    for i, name in enumerate(EDGES):
        m = [25.0] * 5
        m[i] = 19.9
        entries = lib.modelEdgeClearance(synth(tuple(m)))
        bad = lib.modelEdgeClearanceViolations(entries)
        assert [b['edge'].split(' (')[0] for b in bad] == [name], \
            '19.9 km on %s: violations were %r' % (name, [b['edge'] for b in bad])
        text = lib.formatModelEdgeClearanceAlert(bad[0])
        for need in (name, '19.900 km', '20 km', bad[0]['par_name']):
            assert need in text, 'alert for %s lacks %r: %s' % (name, need, text)


def check_alert_gives_the_value_that_reaches_20_km():
    p = synth((25, 25, 10, 25, 25))
    bad = lib.modelEdgeClearanceViolations(lib.modelEdgeClearance(p))
    assert len(bad) == 1 and bad[0]['par_name'] == 'par.ymin'
    # fault at y=0, floor 20 km -> par.ymin = -20000
    assert abs(bad[0]['required_m'] - (-20 * KM)) < 1e-6, bad[0]
    assert repr(bad[0]['required_m']) in lib.formatModelEdgeClearanceAlert(bad[0])


def check_exactly_20_km_passes_with_round_off():
    for jitter in (0.0, -1e-9, 1e-9, -4e-4):   # metres, below the 1 mm tolerance
        p = synth((20, 20, 20, 20, 20))
        p.xmin += jitter
        bad = lib.modelEdgeClearanceViolations(lib.modelEdgeClearance(p))
        assert not bad, '20.0 km (jitter %g m) flagged: %r' % (jitter, bad)


def check_nan_fails():
    p = synth((25, 25, 25, 25, 25))
    p.zmin = float('nan')
    bad = lib.modelEdgeClearanceViolations(lib.modelEdgeClearance(p))
    assert [b['edge'].split(' (')[0] for b in bad] == ['z low'], \
        'NaN z low was not flagged: %r' % bad


def check_multifault_takes_the_extreme_over_faults():
    gf = [(-15 * KM, 15 * KM, -4.0 * KM, -4.0 * KM, -15 * KM, 0.0),
          (-10 * KM, 20 * KM, 6.0 * KM, 6.0 * KM, -18 * KM, 0.0)]
    p = synth((25, 25, 25, 25, 25), faultgeom=gf, ntotft=2)
    p.xmin, p.xmax, p.ymin, p.ymax, p.zmin = -40 * KM, 40 * KM, -24 * KM, 26 * KM, -43 * KM
    d = dist(p)
    want = {'x low': 25, 'x high': 20, 'y low': 20, 'y high': 20, 'z low': 25}
    for k, v in want.items():
        assert abs(d[k] - v) < 1e-9, 'two faults %s: got %r km, want %r' % (k, d[k], v)


def check_missing_attribute_raises():
    p = synth((25, 25, 25, 25, 25))
    del p.xmin
    try:
        lib.modelEdgeClearance(p)
    except AttributeError:
        return
    raise AssertionError('missing par.xmin did not raise')


def _sh(cmd, cwd, env=None):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=env)


def check_case_setup_enforcing_and_report_only():
    env = dict(os.environ, EQDYNAROOT=ROOT)
    with tempfile.TemporaryDirectory() as tmp:
        def newcase(name, enforce, enlarge):
            d = os.path.join(tmp, name)
            r = _sh([os.path.join(ROOT, 'scripts', 'create.newcase'), d, 'test.tpv8'], tmp, env)
            assert r.returncode == 0, 'create.newcase failed: %s' % r.stderr
            if enforce:
                path = os.path.join(d, 'lib.py')
                text = open(path).read()
                old = 'ENFORCE_MODEL_EDGE_CLEARANCE = False'
                assert text.count(old) == 1, 'lib.py has no single %r line' % old
                open(path, 'w').write(text.replace(old, 'ENFORCE_MODEL_EDGE_CLEARANCE = True'))
            if enlarge:
                with open(os.path.join(d, 'user_defined_params.py'), 'a') as f:
                    f.write('\npar.xmin, par.xmax = par.fxmin - 25e3, par.fxmax + 25e3\n'
                            'par.ymin, par.ymax = par.fymin - 25e3, par.fymax + 25e3\n'
                            'par.zmin = par.fzmin - 25e3\n')
            return d

        # enforcing, below floor (test.tpv8 as shipped: x 7, y 10/12, z 7 km)
        d = newcase('enf_bad', True, False)
        before = sorted(set(os.listdir(d)) - {'__pycache__'})
        r = _sh([sys.executable, 'case.setup'], d, env)
        assert r.returncode != 0, 'enforcing case.setup exited 0 on a below-floor case:\n' + r.stdout
        assert 'ALERT' in r.stdout and 'x low (along strike)' in r.stdout, r.stdout
        after = sorted(set(os.listdir(d)) - {'__pycache__'})  # import byproduct, not output
        assert after == before, 'enforcing abort generated files: %r' % sorted(set(after) - set(before))

        # report-only, same case
        d = newcase('rep_bad', False, False)
        r = _sh([sys.executable, 'case.setup'], d, env)
        assert r.returncode == 0, 'report-only case.setup failed:\n%s\n%s' % (r.stdout, r.stderr)
        assert 'ALERT' in r.stdout and 'REPORT-ONLY' in r.stdout, r.stdout
        assert os.path.getsize(os.path.join(d, 'bGlobal.txt')) > 0, 'report-only wrote no bGlobal.txt'

        # enforcing, enlarged: passes, all five distances printed, no ALERT
        d = newcase('enf_ok', True, True)
        r = _sh([sys.executable, 'case.setup'], d, env)
        assert r.returncode == 0, 'enforcing case.setup refused an enlarged case:\n%s\n%s' % (r.stdout, r.stderr)
        assert 'ALERT' not in r.stdout and r.stdout.count(' km  (par.') == 5, r.stdout
        assert os.path.getsize(os.path.join(d, 'bGlobal.txt')) > 0


def load_par(case):
    d = os.path.join(ROOT, 'case_input', case)
    r = subprocess.run([sys.executable, '-c', CHILD], cwd=d, capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=os.path.join(ROOT, 'scripts')))
    lines = [l for l in r.stdout.splitlines() if l.startswith('EDGEPAR ')]
    if r.returncode != 0 or len(lines) != 1:
        raise AssertionError('cannot load %s (exit %d): %s' % (case, r.returncode, r.stderr.strip()[-400:]))
    a = json.loads(lines[0][len('EDGEPAR '):])
    if a['faultgeom'] is not None:
        a['faultgeom'] = [tuple(b) for b in a['faultgeom']]
    for k in ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'dip', 'ntotft'):
        assert a[k] is not None, '%s: par.%s is not set' % (case, k)
    return SimpleNamespace(**a)


def check_registered_cases_table():
    rows, below = [], []
    for case in testNameList.nameList:
        entries = lib.modelEdgeClearance(load_par(case))
        d = [e['distance_m'] / KM for e in entries]
        bad = lib.modelEdgeClearanceViolations(entries)
        rows.append('  %-16s %7.2f %7.2f %7.2f %7.2f %7.2f   %s'
                    % ((case,) + tuple(d) + ('BELOW: ' + ', '.join(b['edge'].split(' (')[0] for b in bad)
                                              if bad else 'ok',)))
        if bad:
            below.append(case)
    print('  %-16s %7s %7s %7s %7s %7s   (km, floor %.0f)'
          % ('case', 'x low', 'x high', 'y low', 'y high', 'z low', lib.MODEL_EDGE_CLEARANCE_FLOOR_M / KM))
    print('\n'.join(rows))
    print('  %d of %d cases below the floor (%s)' % (
        len(below), len(testNameList.nameList),
        'ENFORCING' if lib.ENFORCE_MODEL_EDGE_CLEARANCE else 'REPORT-ONLY, not a failure'))
    assert len(rows) == len(testNameList.nameList) and len(rows) > 0
    if lib.ENFORCE_MODEL_EDGE_CLEARANCE:
        assert not below, 'below the 20 km floor: %s' % ', '.join(below)


def main():
    checks = [check_planar_distances_by_hand,
              check_dipping_uses_whole_y_extent,
              check_negative_dip_tilts_to_y_minus,
              check_each_edge_at_19_9_fails_naming_it,
              check_alert_gives_the_value_that_reaches_20_km,
              check_exactly_20_km_passes_with_round_off,
              check_nan_fails,
              check_multifault_takes_the_extreme_over_faults,
              check_missing_attribute_raises,
              check_case_setup_enforcing_and_report_only,
              check_registered_cases_table]
    failures = []
    for c in checks:
        try:
            c()
            print('  ok    %s' % c.__name__)
        except AssertionError as e:
            failures.append(str(e))
            print('  FAIL  %s: %s' % (c.__name__, e))
    if failures:
        print('\nFAIL test_model_edge_clearance (%d check(s))' % len(failures))
        return 1
    print('\nSUCCESS test_model_edge_clearance')
    return 0


if __name__ == '__main__':
    sys.exit(main())
