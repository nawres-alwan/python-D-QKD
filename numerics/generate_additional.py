"""Predeclared Stage 9 reproduction of additional publication reference controls.

Uses the archived Phase 8 generator unchanged. LP solutions only propose
coefficients; residual certification and finite-key arithmetic are exact.
This is a new reproducible run, not a claim of byte identity to a missing ZIP.
"""
from fractions import Fraction as F
from pathlib import Path
import csv, json, sys, hashlib, platform
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'reference/phase8'))
import phase8_benchmark as p8
v,p6=p8.v,p8.p6
OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
NS=(10**10,10**12,10**14)
AMPLITUDES=tuple(map(F,['0','.005','.025','.05','.1','.2','.4','.8']))
C=F(282842712474619,400000000000000)
COS=(F(1),C,F(0),-C,F(-1),-C,F(0),C)
CROSS_NS=tuple(sorted({i*10**e for e in range(8,14) for i in (1,2,5)}|{10**14}))
CONF={'scope':'Synthetic sequential reference-model calculations; no experimental device certificate or claimed exact missing-archive reproduction.',
      'security':'eps_PA=eps_EV=4e-9; ideal authentication; weighted accepted-branch secrecy',
      'basis':'pX_A=pX_B=1/2','distance_km':50,'all_classes_retained':True,
      'static_profile':list(map(str,p8.STATIC)),'harmonic_profile':'e_m=3/200+A(1-c_m)/4',
      'harmonic_cosines':list(map(str,COS)),'amplitudes':list(map(str,AMPLITUDES)),
      'harmonic_N':list(NS),'refined_static_N':list(CROSS_NS),'M':[1,2,4,8],
      'caps':list(map(str,p8.CAPS)),'alpha_grid':list(map(str,p8.ALPHAS)),
      'source_config':p8.config(F(1,2),10,('4/5','1/10','1/10')),
      'eta':'17/200','background':str(p8.PD),'J':{'SP':4,'WCP':24},
      'selection_timing':'All profiles, partitions, caps, Renyi grid, acceptance and lengths determined before protocol data.',
      'reconciliation':'Common per source/profile/N; theoretical universal-hash/Hamming-ball construction.',
      'chronology':'64 contiguous blocks in row-major order; each block has N/64 rounds. Periodic class=w; monotone class=t.',
      'chronology_labels':{'pooled':'0','balanced_mixed':'(t+w) mod 8','class_aligned':'error class','time_bin':'t'},
      'notes':'Phase8 Hoeffding acceptance and variance conventions; not Phase9 matched benchmark conventions.'}
(OUT/'additional_config.json').write_text(json.dumps(CONF,indent=2)+'\n')

def csvwrite(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def reset():
    p8.rows.clear();p8.exact.clear();p8.effects.clear();p8.certs.clear()
    for k in p8.counts:p8.counts[k]=0
def save(prefix):
    rows=[dict(x) for x in p8.rows]; budgets=[dict(x) for x in p8.exact]
    certs=list(p8.certs.values())
    csvwrite(OUT/(prefix+'_selected.csv'),rows)
    (OUT/(prefix+'_budgets.json')).write_text(json.dumps(budgets,indent=2)+'\n')
    (OUT/(prefix+'_certificates.json')).write_text(json.dumps(certs,indent=2)+'\n')
    print(prefix, 'selected',len(rows),'budgets',len(budgets),'certificates',len(certs),dict(p8.counts),flush=True)
    return rows,budgets,certs

def main():
    reset()
    for A in AMPLITUDES:
        ee=tuple(F(3,200)+A*(1-c)/4 for c in COS)
        for source in ('SP','WCP'):
            p8.evaluate_case('harmonic_A='+str(A),50,ee,p8.ALL,source,mode='partition',Nvals=NS)
        print('Harmonic amplitude',str(A),'complete',flush=True)
    hr,hb,hc=save('harmonic')
    reset()
    for source in ('SP','WCP'):
        p8.evaluate_case('refined_static',50,p8.STATIC,p8.ALL,source,mode='partition',Nvals=CROSS_NS)
    cr,cb,cc=save('refined_static')
    # Build the 64-block control from actual coefficient families. Its exact
    # equality with pooled or class-aligned certificates is checked below.
    indices={(z['source'],z['N'],z['method'],z['cap']):z for z in cb}
    caplist=lambda s:(F(0),) if s=='SP' else p8.CAPS
    matrices=[];maps=[];chosen=[]
    for schedule in ('periodic','monotone'):
        cells=[{'t':t,'w':w,'error_class':w if schedule=='periodic' else t}
               for t in range(8) for w in range(8)]
        for policy in ('pooled','balanced_mixed','class_aligned','time_bin'):
            label=lambda cell: 0 if policy=='pooled' else (cell['t']+cell['w'])%8 if policy=='balanced_mixed' else cell['error_class'] if policy=='class_aligned' else cell['t']
            groups={j:[c for c in cells if label(c)==j] for j in sorted({label(c) for c in cells})}
            anchors={j:sum((p8.STATIC[c['error_class']] for c in group),F(0))/len(group) for j,group in groups.items()}
            aligned=policy=='class_aligned' or policy=='time_bin' and schedule=='monotone'
            mapped_method='M8' if aligned else 'M1'
            matrices.append({'schedule':schedule,'policy':policy,'cell_labels':[label(c) for c in cells],
                             'error_classes':[c['error_class'] for c in cells],
                             'anchors':{str(k):str(x) for k,x in anchors.items()},'mapped_method':mapped_method})
            for source in ('SP','WCP'):
                cfg=p8.config(F(1,2),10,('4/5','1/10','1/10'));eta=(F(17,200),)*2
                for N in NS:
                    candidates=[]
                    for cap in caplist(source):
                        score=[p8.score_row(source,cfg,anchors[label(c)],p8.STATIC[c['error_class']],eta,p8.PD,cap) for c in cells]
                        agg=p6.aggregate([a[:5] for a in score]);target=indices[(source,N,mapped_method,str(cap))]
                        for key in ('range','var','hon_lo','hon_hi'):assert agg[key]==F(target[key]),(schedule,policy,source,key)
                        assert p8.ec_for(source,cfg,p8.STATIC,eta,p8.PD,p8.ALL,N,F(0))==(target['kmax'],target['emax'],target['ec'])
                        maps.append({'schedule':schedule,'policy':policy,'source':source,'N':N,'cap':str(cap),
                                     'mapped_scenario':'refined_static','mapped_method':mapped_method,
                                     'cell_cert_ids':[a[5] for a in score],
                                     'verified_equal':['range','var','hon_lo','hon_hi','kmax','emax','ec'],
                                     'raw':target['raw'],'ell':target['ell'],'J':target['J']})
                        candidates.append(target)
                    best=max(candidates,key=lambda z:F(z['raw']))
                    chosen.append({'schedule':schedule,'policy':policy,'source':source,'N':N,'blocks':64,
                                   'rounds_per_block':N//64,'mapped_method':mapped_method,'cap':best['cap'],
                                   'alpha':best['alpha'],'J':best['J'],'EC_bits':best['ec'],
                                   'secure_key_bits':best['ell'],'rate_bits_per_emitted_round':v.dec(F(best['ell'],N),15),
                                   'epsilon_reference':str(p6.EP_PA+p6.EP_EV),'scope':'SYNTHETIC_LABEL_ALIGNMENT_CONTROL'})
    (OUT/'chronology_definition.json').write_text(json.dumps(matrices,indent=2)+'\n')
    (OUT/'chronology_candidate_mappings.json').write_text(json.dumps(maps,indent=2)+'\n')
    csvwrite(OUT/'chronology_selected.csv',chosen)
    print('Chronology',len(chosen),'selected rows;',len(maps),'exact candidate mappings PASS',flush=True)
    summary={'python':platform.python_version(),'numpy':p8.np.__version__,'scipy':p8.scipy.__version__,
             'harmonic':{'selected':len(hr),'budgets':len(hb),'certificates':len(hc)},
             'refined_static':{'selected':len(cr),'budgets':len(cb),'certificates':len(cc)},
             'chronology':{'selected':len(chosen),'candidate_mappings':len(maps)},
             'reference_generator_sha256':hashlib.sha256((ROOT/'reference/phase8/phase8_benchmark.py').read_bytes()).hexdigest()}
    (OUT/'generation_summary.json').write_text(json.dumps(summary,indent=2)+'\n')

if __name__=='__main__':main()
