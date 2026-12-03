import json, sys, os
import timing as t
r = sys.argv[1]; src = sys.argv[2] if len(sys.argv) > 2 else 'SP'
D = json.load(open(os.path.join(t.d.HERE, 'output', 'timing_r%s_%s.json' % (r, src))))
for L in (20, 40, 60, 80, 100, 120, 140):
    print('--- r=%s ps/km  L=%d km   sigma_tau=%.0f ps' % (r, L, (float(r) * L) ** 2 ** 0.5 if False else (((float(r) * L) ** 2 + 100) ** 0.5)))
    print('   class errors e(step 0..4) = %s' % ' '.join('%.3f' % t.e_class(c, L, float(r)) for c in range(5)))
    for name in ('sector_sched', 'class_sched'):
        k = D[name]['keys'].get(str(L))
        if k: print('   %-13s A=%-13d B=%-13d C=%-13d D=%-13d' % (name, k['A'], k['B'], k['C'], k['D']))
