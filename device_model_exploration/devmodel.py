"""Device model for sector-conditioned errors (exploratory analysis; not part of the certified release).

Phase-only model of the paper (Prop. 'Holonomy-to-QBER'): e_m = (1 - V cos Delta_m)/2, with
Delta_m the residual compensation phase between Alice's imposed phase and Bob's compensation.
Sector-independent noise only lowers the effective visibility; heterogeneity needs a
sector-DEPENDENT Delta_m.  Mechanisms modelled (all are *assumed* magnitudes, not measurements):

  eps    differential relative gain (V_pi) error between Alice's and Bob's modulators: Delta = eps*theta
  c3     differential cubic nonlinearity, radians at theta = pi:  Delta += c3 (theta/pi)^3
  sig    relative per-round drive-amplitude noise: phase noise std = sig*|theta|; <cos> -> cos(Delta) exp(-sig^2 theta^2/2)
  rho    differential inter-symbol residue of a finite-bandwidth modulator: Delta = rho*wrap(theta_prev - theta_m),
         averaged over the previous label with the transition statistics of the reference schedule
  wrap   'centered': theta in (-pi, pi]  (controller applies the shortest equivalent phase)
         'unwrapped': theta in [0, 2 pi)
"""
import math, os, sys, json, tempfile
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
M = 8
TH = [2 * math.pi * m / M for m in range(M)]

def wrap(x):
    y = (x + math.pi) % (2 * math.pi) - math.pi
    return math.pi if y == -math.pi else y

def theta_of(m, mode):
    return wrap(TH[m]) if mode == 'centered' else TH[m]

def profile(V=0.97, eps=0.0, c3=0.0, sig=0.0, rho=0.0, mode='centered', trans=None):
    e = []
    for m in range(M):
        t = theta_of(m, mode)
        if rho:
            col = [trans[p][m] for p in range(M)]; s = sum(col)
            val = 0.0
            for p in range(M):
                d = eps * t + c3 * (t / math.pi) ** 3 + rho * wrap(TH[p] - TH[m])
                val += col[p] / s * (V * math.exp(-0.5 * (sig * t) ** 2) * math.cos(d))
        else:
            d = eps * t + c3 * (t / math.pi) ** 3
            val = V * math.exp(-0.5 * (sig * t) ** 2) * math.cos(d)
        e.append((1 - val) / 2)
    return e

def h2(x):
    return 0.0 if x <= 0 or x >= 1 else -x * math.log2(x) - (1 - x) * math.log2(1 - x)

def stats(e, keep=0.08):
    mean = sum(e) / M; var = sum((x - mean) ** 2 for x in e) / M
    jensen = h2(mean) - sum(h2(x) for x in e) / M
    return dict(mean=mean, std=math.sqrt(var), emin=min(e), emax=max(e), retained=sum(1 for x in e if x <= keep),
                jensen_bits=jensen, first_order_bits=2 * var / math.log(2))

# ------------------------------------------------------------------ certified engine (weighted copy, equal weights)
# phase6_finite_key.py, verify_certificates.py and inputs/ are the unmodified repository files; only the weighted
# benchmark module (engine/phase8_benchmark_weighted.py) differs from numerics/reference/phase8 (see README.md).
REF = os.path.join(REPO, 'numerics', 'reference', 'phase8')
sys.path.insert(0, REF)
sys.path.insert(0, os.path.join(HERE, 'engine'))
os.environ['OUTDIR'] = tempfile.mkdtemp(prefix='devmodel_engine_')   # engine scratch output, discarded
os.environ.pop('SECTOR_WEIGHTS', None)
import phase8_benchmark_weighted as pb

def fr(e):
    return tuple(min(F(1, 2), max(F(0), F(x).limit_denominator(10 ** 12))) for x in e)

def keys(e, L, N=10 ** 12, src='SP'):
    ee = fr(e); kept = tuple(i for i, x in enumerate(ee) if x <= pb.E_KEEP)
    z = pb.evaluate_case('dev', L, ee, kept, src, Nvals=(N,))
    return {m: z[m]['ell'] for m in 'ABCD'}, kept

def reach(e, N=10 ** 12, src='SP'):
    res = {}
    def one(L):
        if L not in res: res[L] = keys(e, L, N, src)[0]
    for L in range(0, 201, 10): one(L)
    t = set()
    for L in range(0, 200, 10):
        if any((res[L][m] > 0) != (res[L + 10][m] > 0) for m in 'ABCD'): t.update(range(L + 1, L + 10))
    for L in sorted(t): one(L)
    out = {}
    for m in 'ABCD':
        pos = [L for L, z in res.items() if z[m] > 0]
        out[m] = max(pos) if pos else None
    return out
