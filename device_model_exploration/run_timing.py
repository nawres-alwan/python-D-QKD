import sys, json, time, os
import timing as t
import devmodel as d

r = float(sys.argv[1]); src = sys.argv[2] if len(sys.argv) > 2 else 'SP'
out = {'r': r, 'src': src}
T0 = time.time()
CASES = {
    'sector_sched': (lambda L: t.sector_profile(L, r, 'sched'), t.SECTOR_W),
    'sector_iid':   (lambda L: t.sector_profile(L, r, 'iid'),   t.UNI),
    'class_sched':  (lambda L: t.slot_errors(L, r),             t.slots(t.class_freqs('sched'))),
    'class_iid':    (lambda L: t.slot_errors(L, r),             t.slots(t.class_freqs('iid'))),
}
for name, (ef, w) in CASES.items():
    reach, res = t.reach(ef, w, src=src)
    out[name] = {'reach': reach, 'keys': {str(L): res[L] for L in sorted(res) if L % 10 == 0}}
    print('r=%g %-13s reach A/B/C/D = %s   (%.0fs)' % (r, name, '/'.join(str(reach[m]) for m in 'ABCD'), time.time() - T0), flush=True)
os.makedirs(os.path.join(d.HERE, 'output'), exist_ok=True)
json.dump(out, open(os.path.join(d.HERE, 'output', 'timing_r%g_%s.json' % (r, src)), 'w'))
