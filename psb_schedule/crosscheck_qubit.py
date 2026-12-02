#!/usr/bin/env python3
"""Independent cross-check of the qubit stage of psb_schedule.py (requires numpy and scipy).

The windowed phase gamma_k, the overlap and the sector labels of psb_schedule.run() are
recomputed with a direct matrix implementation: 2x2 Hamiltonians H_s = (1/2)(lam1 sx + lam2 sz),
step unitaries expm(-i H_s h) from scipy.linalg.expm, <H> from state vectors, the overlap
<psi_k|psi_{k+1}> and gamma_k = arg(overlap) + sum_s <psi_s|H_s|psi_s> h  (mod 2 pi).
It uses the same hyperchaotic samples (the map F of psb_schedule) and therefore tests only the
hand-written SU(2) step, the overlap/phase formula and the quantizer.

usage: python crosscheck_qubit.py [--windows 40] [--steps 2000]
"""
import argparse, math
import numpy as np
from scipy.linalg import expm
import psb_schedule as S

ap = argparse.ArgumentParser()
ap.add_argument('--windows', type=int, default=40)
ap.add_argument('--steps', type=int, default=2000)
a = ap.parse_args()
sp = dict(S.SPEC); L = a.steps; sp['L'] = L
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex)

# hyperchaotic samples exactly as in S.run()
x = sp['x0']
for _ in range(sp['n_discard']): x = S.F(x, sp['p'], sp['h'])
psi = np.array([1, 1], complex) / math.sqrt(2.0)
h = sp['h']; maxdiff = 0.0; mism = 0
ref = S.run(a.windows, sp, want_labels=a.windows)
for k in range(a.windows):
    psi = psi / np.linalg.norm(psi); psi0 = psi.copy(); dyn = 0.0
    for _ in range(L):
        xt0 = min(1.0, max(-1.0, 2.0 * (x[0] - sp['lo'][0]) / (sp['hi'][0] - sp['lo'][0]) - 1.0))
        xt1 = min(1.0, max(-1.0, 2.0 * (x[1] - sp['lo'][1]) / (sp['hi'][1] - sp['lo'][1]) - 1.0))
        l1 = sp['lambda0'][0] + sp['alpha'] * xt0; l2 = sp['lambda0'][1] + sp['alpha'] * xt1
        H = 0.5 * (l1 * sx + l2 * sz)
        dyn += float(np.real(np.vdot(psi, H @ psi))) * h
        psi = expm(-1j * H * h) @ psi
        x = S.F(x, sp['p'], sp['h'])
    ov = np.vdot(psi0, psi)
    g = (np.angle(ov) + dyn) % (2 * math.pi)
    lab = S.sector(g, sp['M'])
    if lab != ref['labels_head'][k]: mism += 1
    d = abs(g - ref['gamma_head'][k]); d = min(d, 2 * math.pi - d); maxdiff = max(maxdiff, d)
print('windows', a.windows, 'L', L, 'label mismatches vs psb_schedule.run:', mism, 'of', a.windows,
      '; max |gamma_matrix - gamma_run| = %.2e rad' % maxdiff)
print('label counts in the checked windows:', [ref['labels_head'].count(m) for m in range(sp['M'])])
print('final-state norm deviation (matrix version):', abs(np.linalg.norm(psi) - 1.0))
