#!/usr/bin/env python3
"""Summarize outputs of psb_schedule.py: sector populations, deviation from 1/M, chi-square
test against equal populations, and the first-order transition structure.

usage:  python summarize_schedule.py out1.json [out2.json ...]  [--csv table.csv]
Standard library only.
"""
import json, math, sys

def gammaincc(a, x):
    """Regularized upper incomplete gamma Q(a, x) (series for P, valid for x < a + 1, else
    continued fraction), standard library only."""
    if x <= 0: return 1.0
    lg = math.lgamma(a)
    if x < a + 1.0:
        term = 1.0 / a; s = term; n = 0
        while abs(term) > 1e-16 * abs(s):
            n += 1; term *= x / (a + n); s += term
        return 1.0 - s * math.exp(-x + a * math.log(x) - lg)
    tiny = 1e-300
    b = x + 1.0 - a; c = 1.0 / tiny; d = 1.0 / b; h = d
    for i in range(1, 10000):
        an = -i * (i - a); b += 2.0
        d = an * d + b; d = tiny if abs(d) < tiny else d
        c = b + an / c; c = tiny if abs(c) < tiny else c
        d = 1.0 / d; delta = d * c; h *= delta
        if abs(delta - 1.0) < 1e-16: break
    return math.exp(-x + a * math.log(x) - lg) * h

def chi2_sf(x, dof):
    return gammaincc(dof / 2.0, x / 2.0)

def summarize(d):
    pops = d['populations']; M = len(pops); n = sum(pops); e = n / M
    chi = sum((v - e) ** 2 / e for v in pops)
    fr = [v / n for v in pops]
    return dict(L=d['spec']['L'], tau=d['spec']['L'] * d['spec']['h'], windows=d['N'], kept=n,
                undefined=d['undefined'], populations=pops, fractions=fr,
                max_rel_dev=max(abs(f * M - 1.0) for f in fr), chi2=chi, dof=M - 1,
                p_value=chi2_sf(chi, M - 1), min_overlap=d['min_overlap'],
                transition=transition_test(d.get('transition_counts')))

def transition_test(tr):
    """Pearson chi-square of the MxM lag-1 transition counts against independence of consecutive labels."""
    if not tr: return None
    M = len(tr); rows = [sum(r) for r in tr]; cols = [sum(tr[i][j] for i in range(M)) for j in range(M)]; T = sum(rows)
    chi = sum((tr[i][j] - rows[i] * cols[j] / T) ** 2 / (rows[i] * cols[j] / T)
              for i in range(M) for j in range(M) if rows[i] and cols[j])
    dof = (M - 1) * (M - 1)
    return dict(chi2=chi, dof=dof, p_value=chi2_sf(chi, dof))

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    csv = None
    if '--csv' in sys.argv:
        csv = sys.argv[sys.argv.index('--csv') + 1]; args = [a for a in args if a != csv]
    rows = []
    for f in args:
        s = summarize(json.load(open(f))); rows.append(s)
        print('%-32s L=%-6d tau=%-6g windows=%-5d chi2=%6.2f (dof %d, p=%.3g)  max|M f_m - 1|=%.3f  min|overlap|=%.4f'
              % (f.split('/')[-1], s['L'], s['tau'], s['windows'], s['chi2'], s['dof'], s['p_value'], s['max_rel_dev'], s['min_overlap']))
        print('   N_m =', s['populations'])
        if s['transition']:
            t = s['transition']
            print('   lag-1 independence of consecutive labels: chi2=%.1f (dof %d, p=%.2g)' % (t['chi2'], t['dof'], t['p_value']))
    if csv:
        with open(csv, 'w', newline='') as fh:
            fh.write('L,tau,windows,kept,undefined,' + ','.join('N_%d' % m for m in range(8)) + ',chi2_7dof,p_value,max_rel_dev,min_overlap\n')
            for s in sorted(rows, key=lambda r: r['L']):
                fh.write('%d,%g,%d,%d,%d,%s,%.4f,%.4g,%.4f,%.5f\n' % (s['L'], s['tau'], s['windows'], s['kept'], s['undefined'],
                         ','.join(str(v) for v in s['populations']), s['chi2'], s['p_value'], s['max_rel_dev'], s['min_overlap']))
