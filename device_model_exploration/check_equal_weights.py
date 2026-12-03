"""Equal-weight consistency check.

The weighted benchmark module (engine/phase8_benchmark_weighted.py) must reproduce the unmodified Phase 8
module (numerics/reference/phase8/phase8_benchmark.py) exactly when all eight sector weights are 1/8.
This script evaluates the same cases with both modules and compares the integer key lengths of the four
analyses A, B, C, D.  Exit status 0 means that every compared key length is identical.

    python check_equal_weights.py
"""
import importlib.util
import os
import shutil
import sys
import tempfile
from fractions import Fraction as F

import devmodel as d            # loads the weighted module as d.pb (equal weights: SECTOR_WEIGHTS unset)

assert tuple(d.pb.WEIGHTS) == (F(1, 8),) * 8

# unmodified Phase 8 module, imported from a temporary copy so that nothing is written into the repository
tmp = tempfile.mkdtemp(prefix='phase8_ref_copy_')
dst = os.path.join(tmp, 'phase8')
shutil.copytree(d.REF, dst, ignore=shutil.ignore_patterns('__pycache__', 'results'))
spec = importlib.util.spec_from_file_location('phase8_benchmark_unmodified', os.path.join(dst, 'phase8_benchmark.py'))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

PROFILES = {
    'gain error 5% (unwrapped)': d.profile(eps=0.05, mode='unwrapped'),
    'gain error 20% (unwrapped)': d.profile(eps=0.20, mode='unwrapped'),
    'hand-made spread': [0.010, 0.020, 0.030, 0.050, 0.070, 0.090, 0.120, 0.200],
    'sector-independent': [0.0150] * 8,
}
CASES = [(L, src) for L in (0, 20, 60, 100) for src in ('SP',)] + [(10, 'WCP')]

bad = 0
for name, e in PROFILES.items():
    ee = d.fr(e)
    kept = tuple(i for i, x in enumerate(ee) if x <= ref.E_KEEP)
    for L, src in CASES:
        a = ref.evaluate_case('chk', L, ee, kept, src, Nvals=(10 ** 12,))
        b = d.pb.evaluate_case('chk', L, ee, kept, src, Nvals=(10 ** 12,))
        ka = {m: a[m]['ell'] for m in 'ABCD'}
        kb = {m: b[m]['ell'] for m in 'ABCD'}
        same = ka == kb
        bad += not same
        print('%-28s L=%3d %-3s retained=%d  %s  %s' % (name, L, src, len(kept), 'identical' if same else 'DIFFERENT',
                                                       '/'.join(str(ka[m]) for m in 'ABCD')))
shutil.rmtree(tmp, ignore_errors=True)
print('\nresult:', 'all compared key lengths identical' if not bad else '%d case(s) differ' % bad)
sys.exit(1 if bad else 0)
