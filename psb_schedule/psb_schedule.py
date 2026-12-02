#!/usr/bin/env python3
"""Reference realization of the public PSB sector schedule (declared reference model).

This script fixes, in executable form, every ingredient of the public schedule of the
manuscript:  F (hyperchaotic map), the control embedding Lambda, the qubit Hamiltonian,
the PSB windowed phase gamma_k (Definition 1), the quantizer Q_M (Definition 2), and the
tie / undefined-window rules.  It outputs the sector labels m_k and the realized sector
populations N_m.

Scope: this is a *specification and a reference realization*.  The numerical key-rate
results of the manuscript do not use it; they assume equal emitted class populations.
Nothing here is a hardware realization or a security argument.

Reproducibility: the hyperchaotic part uses only +, -, * and division by constants in IEEE-754
double precision with the fixed evaluation order below, so the sequence x_k is bit-identical
on any IEEE-754 platform.  The qubit part uses math.cos/sin/atan2/sqrt; a last-ulp difference
could move a window across a sector boundary only if gamma_k lies within ~1e-12 of it.
The hyperchaotic flow is extremely sensitive (largest Lyapunov exponent ~ 47 per time unit),
so the schedule is NOT reproducible by an independent integrator or tolerance; it is
defined by the map F below.

The window length L, the normalization bounds, the control gain and offsets and the initial
qubit state are declared reference choices, not derived from a security argument.  With short
windows (tau = L h <= 1) every window falls in sector 0; the labels spread over the eight
sectors only for tau of order 10 or more (see sensitivity_window_length.csv).

usage:
    python psb_schedule.py --selftest                                          # known-answer test, ~30 s
    python psb_schedule.py --windows 2000 --labels 2000 --out reference.json   # reference record, ~17 min
"""
import argparse, hashlib, json, math, sys, time

# ---------------------------------------------------------------- specification
SPEC = {
    # F: one explicit RK4 step (step h) of  dx_i/dt = (p_i x_{i+1} - p_{i+1} x_{i-2}) x_{i-1},
    #    indices mod 7, p indices mod 7
    "p": (40.0, 60.0, 8.0, 20.0, 0.1, 77.0, 10.0),
    "x0": (1.0, 1.0, 2.0, 2.0, 1.0, 1.0, 0.1),
    "h": 0.001,                     # step of F and of the control update (Delta t)
    "n_discard": 2000,              # transient: first 2000 applications of F are discarded (t = 2)
    # control embedding  lambda_j = lambda0_j + alpha * xt_j,  xt_j = clip(2 (x_j - a_j)/(b_j - a_j) - 1, -1, 1)
    "components": (0, 1),           # x_0 -> lambda_1 (sigma_x), x_1 -> lambda_2 (sigma_z)
    "lo": (-35.0, -30.0),
    "hi": (35.0, 30.0),
    "lambda0": (0.6, 0.25),
    "alpha": 4.0,
    # H(lambda) = (1/2) (lambda_1 sigma_x + lambda_2 sigma_z), hbar = 1; psi(0) = (|0> + |1>)/sqrt(2)
    "L": 50000,                     # control steps per round window (tau = L h = 50)
    "M": 8,                         # number of sectors; theta_m = 2 pi m / M
    "overlap_min": 1e-6,            # windows with |<psi_k|psi_{k+1}>| below this are undefined
}

def f(x, p):
    x0, x1, x2, x3, x4, x5, x6 = x
    p0, p1, p2, p3, p4, p5, p6 = p
    return ((p0 * x1 - p1 * x5) * x6,
            (p1 * x2 - p2 * x6) * x0,
            (p2 * x3 - p3 * x0) * x1,
            (p3 * x4 - p4 * x1) * x2,
            (p4 * x5 - p5 * x2) * x3,
            (p5 * x6 - p6 * x3) * x4,
            (p6 * x0 - p0 * x4) * x5)

def F(x, p=SPEC["p"], h=SPEC["h"]):
    """The public map x_{k+1} = F(x_k): one explicit RK4 step."""
    k1 = f(x, p)
    k2 = f(tuple(x[i] + 0.5 * h * k1[i] for i in range(7)), p)
    k3 = f(tuple(x[i] + 0.5 * h * k2[i] for i in range(7)), p)
    k4 = f(tuple(x[i] + h * k3[i] for i in range(7)), p)
    return tuple(x[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(7))

TWO_PI = 2.0 * math.pi

def sector_u(u, M):
    """Q_M in scaled units u = gamma / (2 pi / M) in [0, M]: nearest integer on the circle Z_M,
    a tie between m and m+1 going to m, and the tie between M-1 and M == 0 going to 0."""
    if u >= M - 0.5:
        return 0
    return int(math.ceil(u - 0.5))

def sector(gamma, M):
    """Q_M applied to gamma in [0, 2 pi).  Exact ties have probability zero; in floating point a tie
    is decided by the computed value u = gamma / (2 pi / M)."""
    return sector_u(gamma / (TWO_PI / M), M)

def run(N, spec=SPEC, want_labels=0, progress=False):
    p, h, L, M = spec["p"], spec["h"], spec["L"], spec["M"]
    c0, c1 = spec["components"]
    a0, a1 = spec["lo"]; b0, b1 = spec["hi"]
    l0, l1 = spec["lambda0"]; alpha = spec["alpha"]
    x = spec["x0"]
    for _ in range(spec["n_discard"]):
        x = F(x, p, h)
    x_after_transient = x
    s2 = 1.0 / math.sqrt(2.0)
    ar, ai, br, bi = s2, 0.0, s2, 0.0              # psi = (a, b), complex as (re, im)
    pops = [0] * M
    labels = []; gammas = []
    undefined = 0
    clipped = 0
    min_overlap = 1e9
    digest = hashlib.sha256()
    prev = None; trans = [[0] * M for _ in range(M)]
    t0 = time.time()
    for k in range(N):
        # renormalise at the window start
        nrm = math.sqrt(ar * ar + ai * ai + br * br + bi * bi)
        ar, ai, br, bi = ar / nrm, ai / nrm, br / nrm, bi / nrm
        sa, sb = (ar, ai), (br, bi)
        dyn = 0.0
        for _ in range(L):
            # control from the state at the start of the step (piecewise constant over [t_s, t_s + h))
            xt0 = 2.0 * (x[c0] - a0) / (b0 - a0) - 1.0
            xt1 = 2.0 * (x[c1] - a1) / (b1 - a1) - 1.0
            if xt0 > 1.0: xt0 = 1.0; clipped += 1
            elif xt0 < -1.0: xt0 = -1.0; clipped += 1
            if xt1 > 1.0: xt1 = 1.0; clipped += 1
            elif xt1 < -1.0: xt1 = -1.0; clipped += 1
            lam1 = l0 + alpha * xt0
            lam2 = l1 + alpha * xt1
            # <H> at psi_s (conserved during the step): (1/2)(lam1 <sx> + lam2 <sz>)
            sx = 2.0 * (ar * br + ai * bi)
            sz = ar * ar + ai * ai - br * br - bi * bi
            dyn += 0.5 * (lam1 * sx + lam2 * sz) * h
            # exact step  U = cos(w h/2) I - i sin(w h/2) (nx sx + nz sz),  w = |lambda|
            w = math.hypot(lam1, lam2)
            if w > 0.0:
                c = math.cos(0.5 * w * h); s = math.sin(0.5 * w * h)
                nx = lam1 / w; nz = lam2 / w
                # psi' = (c a - i s (nz a + nx b),  c b - i s (nx a - nz b))
                tr_a = nz * ar + nx * br; ti_a = nz * ai + nx * bi
                tr_b = nx * ar - nz * br; ti_b = nx * ai - nz * bi
                ar, ai, br, bi = (c * ar + s * ti_a, c * ai - s * tr_a,
                                  c * br + s * ti_b, c * bi - s * tr_b)
            x = F(x, p, h)
        # overlap <psi_k | psi_{k+1}>
        o_re = sa[0] * ar + sa[1] * ai + sb[0] * br + sb[1] * bi
        o_im = sa[0] * ai - sa[1] * ar + sb[0] * bi - sb[1] * br
        mod = math.hypot(o_re, o_im)
        if mod < min_overlap: min_overlap = mod
        if mod < spec["overlap_min"]:
            undefined += 1
            continue
        gamma = (math.atan2(o_im, o_re) + dyn) % TWO_PI
        m = sector(gamma, M)
        pops[m] += 1
        if prev is not None: trans[prev][m] += 1
        prev = m
        digest.update(bytes((m,)))
        if want_labels and len(labels) < want_labels: labels.append(m); gammas.append(gamma)
        if progress and (k + 1) % max(1, N // 10) == 0:
            print('  %d/%d windows, %.0f s' % (k + 1, N, time.time() - t0), file=sys.stderr, flush=True)
    kept = sum(pops)
    return dict(N=N, kept=kept, undefined=undefined, clipped_control_samples=clipped,
                min_overlap=min_overlap, populations=pops,
                fractions=[v / kept for v in pops] if kept else None,
                transition_counts=trans, label_sha256=digest.hexdigest(),
                x_after_transient=[v.hex() for v in x_after_transient], x_final=[v.hex() for v in x],
                labels_head=labels, gamma_head=gammas, seconds=round(time.time() - t0, 1))

# known-answer values of the reference record (L = 50000): bit-exact state after the 2000-step
# transient, and the first 40 sector labels
KAT = {
    "windows": 40,
    "x_after_transient": ['0x1.139fd07fd270fp-4', '0x1.709942044b182p+0', '0x1.871b44bfee4c2p-1',
                          '-0x1.bf3885416f3dbp+0', '-0x1.1507cab264fe8p+1', '0x1.bd6cee9335042p+1',
                          '0x1.107b7bded69c0p-1'],
    "labels": [1, 2, 7, 1, 0, 2, 7, 6, 3, 4, 4, 2, 4, 1, 6, 7, 3, 1, 3, 1, 4, 5, 3, 0, 1, 4, 7, 7, 3, 2, 1, 2,
               1, 3, 4, 4, 7, 3, 5, 1],
    "labels_sha256": "9b3c0568c2729fc47e0f56fedb1268baa1a64e356aaf5dff21bdbb58588ba347",
}

def selftest():
    x = SPEC["x0"]
    for _ in range(SPEC["n_discard"]):
        x = F(x)
    ok_x = [v.hex() for v in x] == KAT["x_after_transient"]
    res = run(KAT["windows"], SPEC, want_labels=KAT["windows"])
    ok_l = res["labels_head"] == KAT["labels"]
    ok_h = hashlib.sha256(bytes(res["labels_head"])).hexdigest() == KAT["labels_sha256"]
    print("state after the 2000-step transient bit-identical:", ok_x)
    print("first %d sector labels identical:" % KAT["windows"], ok_l)
    print("sha256 of the first %d labels identical:" % KAT["windows"], ok_h)
    print("min |overlap| in these windows: %.4f" % res["min_overlap"])
    return ok_x and ok_l and ok_h

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', type=int, default=2000)
    ap.add_argument('--steps', type=int, default=SPEC['L'], help='control steps per window (L)')
    ap.add_argument('--labels', type=int, default=0, help='store the first K labels in the output')
    ap.add_argument('--out', default=None)
    ap.add_argument('--selftest', action='store_true', help='known-answer test of the reference schedule')
    a = ap.parse_args()
    if a.selftest:
        ok = selftest(); print('SELFTEST', 'PASSED' if ok else 'FAILED'); sys.exit(0 if ok else 1)
    spec = dict(SPEC); spec['L'] = a.steps
    res = run(a.windows, spec, a.labels, progress=True)
    res['spec'] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in spec.items()}
    txt = json.dumps(res, indent=1)
    if a.out: open(a.out, 'w').write(txt)
    print(json.dumps({k: res[k] for k in ('N', 'kept', 'undefined', 'clipped_control_samples', 'min_overlap', 'populations', 'fractions', 'seconds')}, indent=1))
