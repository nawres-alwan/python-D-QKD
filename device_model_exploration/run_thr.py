"""Gain error needed for a given sector advantage (C versus A, source: single photon, N = 1e12, L = 20 km).

The sector advantage is not monotone near the retention limit, so the threshold is found by a linear scan over
the gain error (1e-3 steps), not by bisection.
"""
import devmodel as d, math

tgt = (31066017538 - 26511483947) / 26511483947   # primary profile of the manuscript, C versus A at 20 km


def adv(eps, mode, L=20):
    e = d.profile(eps=eps, mode=mode); k, _ = d.keys(e, L)
    if k['A'] == 0: return math.inf if k['C'] > 0 else 0.0
    return (k['C'] - k['A']) / k['A']


def first(th, mode):
    for x in range(1, 1500):
        if adv(x / 1000, mode) >= th: return x / 1000
    return None


def pct(x):
    return 'never up to 150%' if x is None else '%.1f%%' % (100 * x)


print('target (primary profile, C vs A at 20 km): +%.1f%%' % (100 * tgt))
for mode in ('centered', 'unwrapped'):
    hit = first(tgt, mode)
    first8 = next(x / 1000 for x in range(1, 2000) if max(d.profile(eps=x / 1000, mode=mode)) > 0.08)
    detail = ''
    if hit is not None:
        s = d.stats(d.profile(eps=hit, mode=mode)); detail = ' (std e_m=%.3f, max e_m=%.3f)' % (s['std'], s['emax'])
    print('%-9s gain error for +%.1f%% advantage: %s%s; for +1%%: %s; for +0.1%%: %s; first sector above 8%% retention limit: %.1f%%'
          % (mode, 100 * tgt, pct(hit), detail, pct(first(0.01, mode)), pct(first(0.001, mode)), 100 * first8))
print('primary e0 min = 0.4%% -> needs V >= %.4f (floor (1-V)/2); e_d at V=0.97 is 1.5%%' % (1 - 2 * 0.004))
