import json, math, os, sys, time
import devmodel as d

trans = json.load(open(os.path.join(d.REPO, 'psb_schedule', 'reference_schedule_L50000_N2000.json')))['transition_counts']

def line(tag, e, Ls=(20, 30)):
    s = d.stats(e); out = {'tag': tag, 'e': [round(x, 5) for x in e], **s}
    for L in Ls:
        k, kept = d.keys(e, L)
        out['L%d' % L] = k
    return out

# ---- 1. gain-error scan (the dominant, simplest mechanism)
print('== 1. differential gain error eps only (V=0.97, N=1e12, SP source, L=20 km)')
print('mode      eps      std(e_m)   max e_m   retained  Jensen(bits)  A            C            (C-A)/A    B=A?')
rows = []
for mode in ('centered', 'unwrapped'):
    for eps in (0.001, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50):
        e = d.profile(eps=eps, mode=mode); s = d.stats(e); k, kept = d.keys(e, 20)
        rel = (k['C'] - k['A']) / k['A'] if k['A'] else float('nan')
        print('%-9s %5.1f%%   %.5f    %.4f    %d         %.2e   %-12d %-12d %+.4f%%   %s' % (mode, 100 * eps, s['std'], s['emax'], s['retained'], s['jensen_bits'], k['A'], k['C'], 100 * rel, k['B'] == k['A']))
        rows.append((mode, eps, s, k))
    print()

# ---- 2. scenarios combining mechanisms
print('== 2. combined scenarios (assumed magnitudes; V=0.97)')
SC = {
 'good lab    (eps 1%, c3 0.01 rad, amp-noise 0.1%, ISI 1%)': dict(eps=0.01, c3=0.01, sig=0.001, rho=0.01),
 'mediocre    (eps 3%, c3 0.03 rad, amp-noise 0.5%, ISI 3%)': dict(eps=0.03, c3=0.03, sig=0.005, rho=0.03),
 'poor        (eps 5%, c3 0.05 rad, amp-noise 1%,   ISI 5%)': dict(eps=0.05, c3=0.05, sig=0.01, rho=0.05),
 'very poor   (eps 10%, c3 0.10 rad, amp-noise 3%,  ISI 10%)': dict(eps=0.10, c3=0.10, sig=0.03, rho=0.10),
}
for mode in ('centered', 'unwrapped'):
    print('-- phase convention:', mode)
    for name, p in SC.items():
        e = d.profile(mode=mode, trans=trans, **p); s = d.stats(e)
        k20, _ = d.keys(e, 20); r = d.reach(e)
        rel = (k20['C'] - k20['A']) / k20['A'] if k20['A'] else float('nan')   # A = 0: no pooled key, ratio undefined
        print('%-62s e_m=[%s]  std=%.4f max=%.4f  (C-A)/A@20km=%+.3f%%  reach A/B/C/D=%s' % (name, ' '.join('%.3f' % (100 * x) for x in e), s['std'], s['emax'], 100 * rel, '/'.join(str(r[m]) for m in 'ABCD')))
    print()

# Thresholds (gain error needed for a given sector advantage) are computed by run_thr.py and run_thr2.py.
