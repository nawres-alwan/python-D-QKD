"""Matched-pooled-statistics sweep (item 8). Uses the unmodified Phase 8 engine.

Every family has, at every distance L, the SAME pooled (equal-weight) mean
signal-flip probability as the primary dynamic profile (after clipping to
[0,1/2]); the sector yields are identical (same channel), so the pooled
analysis A depends only on quantities that are common to all families.
"""
import sys, json, csv, time
from fractions import Fraction as F
from math import isqrt
import phase8_benchmark as pb

SCALE = {'s000': F(0), 's025': F(1, 4), 's050': F(1, 2), 's075': F(3, 4), 's100': F(1)}
FAMILIES = list(SCALE) + ['grp2', 'grp4']


def primary(L):
    e0, kappa = pb.profiles['local']
    return [min(F(1, 2), max(F(0), e + k * L)) for e, k in zip(e0, kappa)]


def frac_sqrt(x, digits=15):
    """Rational with |r^2 - x| <= ~10^-digits (x >= 0)."""
    d = 10 ** digits
    return F(isqrt(int(x * d * d)), d)


def family(name, L):
    ee = primary(L)
    n = len(ee)
    mean = sum(ee) / n
    if name in SCALE:
        s = SCALE[name]
        out = [mean + s * (e - mean) for e in ee]
    elif name.startswith('grp'):
        # mean-preserving two-group contraction: the k cleanest primary sectors
        # share their average flip, the remaining n-k share theirs
        k = int(name[3:])
        srt = sorted(ee)
        ec = sum(srt[:k]) / k
        en = sum(srt[k:]) / (n - k)
        out = [ec] * k + [en] * (n - k)
    else:
        raise ValueError(name)
    assert sum(out) / n == mean and all(0 <= x <= F(1, 2) for x in out)
    return tuple(out)


def run(fam, src, points=None, nvals=(10 ** 12,)):
    res = {}
    t0 = time.time()

    def one(L):
        ee = family(fam, L)
        kept = tuple(i for i, e in enumerate(ee) if e <= pb.E_KEEP)
        res[L] = pb.evaluate_case('matched_' + fam, L, ee, kept, src, Nvals=nvals)
        return res[L]

    if points is not None:
        for L in points:
            z = one(L)
            print(fam, src, L, {m: z[m]['ell'] for m in 'ABCD'}, 'kept', z['B']['retained'], 'sec', round(time.time() - t0, 1), flush=True)
        return res
    for L in range(0, 201, 10):
        one(L)
    targets = set()
    for L in range(0, 200, 10):
        if any((res[L][m]['ell'] > 0) != (res[L + 10][m]['ell'] > 0) for m in 'ABCD'):
            targets.update(range(L + 1, L + 10))
    for L in sorted(targets):
        one(L)
    return res


def dump(fam, src, res):
    out = pb.OUT
    with (out / f'matched_{fam}_{src}.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['family', 'source', 'L_km', 'A', 'B', 'C', 'D', 'retained_B_D'])
        for L in sorted(res):
            z = res[L]
            w.writerow([fam, src, L] + [z[m]['ell'] for m in 'ABCD'] + [';'.join(map(str, z['B']['retained']))])
    (out / f'exact_{fam}_{src}.json').write_text(json.dumps(pb.exact, indent=1) + '\n')
    (out / f'certs_{fam}_{src}.json').write_text(json.dumps(list(pb.certs.values()), indent=1) + '\n')


if __name__ == '__main__':
    fam, src = sys.argv[1], sys.argv[2]
    pts = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 and sys.argv[3] != 'full' else None
    res = run(fam, src, pts)
    if pts is None:
        for m in 'ABCD':
            pos = [L for L, z in res.items() if z[m]['ell'] > 0]
            print('REACH', fam, src, m, max(pos) if pos else None, flush=True)
        dump(fam, src, res)
    print('counters', pb.counts, flush=True)
