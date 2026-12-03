"""Timing-drift model: sector errors that grow with distance (exploratory analysis; not part of the certified release).

Mechanism (all magnitudes are ASSUMED, not measured):
  * Bob's compensation modulator is driven by a staircase waveform with finite rise (Gaussian edge, std sr).
    The pulse is nominally sampled a guard time g = Ts/2 after the edge into the current level.
  * Fibre delay drifts with temperature (about 40 ps per km per kelvin, a general-knowledge figure), so between
    delay re-calibrations the pulse arrives with a timing offset tau ~ N(0, (r L)^2 + sj^2): r = ps per km of
    RMS drift, sj = distance-independent jitter.
  * A pulse sampled early sees a fraction Q((g + tau)/sr) of the previous step: phase error
    Delta = s * Q((g + tau)/sr), s = |step between the previous and the current phase level|, and
    e = E_tau[(1 - V cos Delta)/2].   (Leading edge only: conservative by about a factor 2.)
  * The error depends on the STEP between consecutive levels, not on the absolute level.
"""
import math, json, os, sys
from fractions import Fraction as F
import devmodel as d

REC = json.load(open(os.path.join(d.REPO, 'psb_schedule', 'reference_schedule_L50000_N2000.json')))
TRANS = REC['transition_counts']; POPS = REC['populations']
M = 8

def cdist(p, m):
    x = abs(p - m) % M
    return min(x, M - x)

def Qf(x):
    return 0.5 * math.erfc(x / math.sqrt(2))

_cache = {}
def e_class(dc, L, r, Ts=500.0, sr=30.0, sj=10.0, V=0.97):
    key = (dc, L, r, Ts, sr, sj, V)
    if key in _cache: return _cache[key]
    g = Ts / 2; sig = math.hypot(r * L, sj); s = dc * math.pi / 4
    n = 2001; tm = 6 * sig; h = 2 * tm / (n - 1); tot = wt = 0.0
    for i in range(n):
        tau = -tm + i * h; w = math.exp(-0.5 * (tau / sig) ** 2)
        tot += w * (1 - V * math.cos(s * Qf((g + tau) / sr))) / 2; wt += w
    _cache[key] = tot / wt
    return _cache[key]

def sector_profile(L, r, mode, **kw):
    """e_m(L) for the sector label m: average over the previous label."""
    out = []
    for m in range(M):
        if mode == 'iid':
            pr = [1.0 / M] * M
        else:
            col = [TRANS[p][m] for p in range(M)]; s = sum(col); pr = [c / s for c in col]
        out.append(sum(pr[p] * e_class(cdist(p, m), L, r, **kw) for p in range(M)))
    return out

def class_freqs(mode):
    if mode == 'iid':
        return [F(1, 8), F(2, 8), F(2, 8), F(2, 8), F(1, 8)]
    cnt = [0] * 5
    for p in range(M):
        for m in range(M): cnt[cdist(p, m)] += TRANS[p][m]
    T = sum(cnt)
    return [F(c, T) for c in cnt]

def slots(pc):
    """5 step classes -> 8 engine slots (classes 1,2,3 are split in two equal slots)."""
    return [pc[0], pc[1] / 2, pc[1] / 2, pc[2] / 2, pc[2] / 2, pc[3] / 2, pc[3] / 2, pc[4]]

def slot_errors(L, r, **kw):
    ec = [e_class(c, L, r, **kw) for c in range(5)]
    return [ec[0], ec[1], ec[1], ec[2], ec[2], ec[3], ec[3], ec[4]]

def run_keys(e, w, L, N=10 ** 12, src='SP'):
    d.pb.WEIGHTS = tuple(w); assert sum(w) == 1
    return d.keys(e, L, N, src)[0]

def reach(efun, w, N=10 ** 12, src='SP'):
    res = {}
    def one(L):
        if L not in res: res[L] = run_keys(efun(L), w, L, N, src)
    for L in range(0, 201, 10): one(L)
    t = set()
    for L in range(0, 200, 10):
        if any((res[L][m] > 0) != (res[L + 10][m] > 0) for m in 'ABCD'): t.update(range(L + 1, L + 10))
    for L in sorted(t): one(L)
    return {m: max([L for L, z in res.items() if z[m] > 0] or [None]) for m in 'ABCD'}, res

SECTOR_W = [F(p, 2000) for p in POPS]
UNI = [F(1, 8)] * 8
