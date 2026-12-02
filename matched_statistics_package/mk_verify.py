lines = open('verify_phase8.py', encoding='utf-8').read().split('\n')
txt = '\n'.join(lines[:80])  # through the 'Reconstructed exact budgets' print

def rep(old, new):
    global txt
    assert txt.count(old) == 1, old[:80]
    txt = txt.replace(old, new)

rep("cs={c['name']:c for c in json.loads((P/'decoy_certificates.json').read_text())}",
    "import glob\ncs={}\nfor fn in sorted(glob.glob(str(P/'certs_*.json'))):\n    for c in json.loads(open(fn).read()):cs[c['name']]=c")

a = txt.index('def err_profile(z):')
b = txt.index('def h2_bounds(x):')
new_err = '''def err_profile(z):
    sc=z['scenario'];L=z['L_km'];fam=sc.split('_',1)[1];assert sc.startswith('matched_')
    prof=C['profiles']['local']
    prim=[min(F(1,2),max(F(0),F(x)+F(y)*L)) for x,y in zip(prof['e0'],prof['kappa'])]
    n=8;mean=sum(prim)/n
    scale={'s000':F(0),'s025':F(1,4),'s050':F(1,2),'s075':F(3,4),'s100':F(1)}
    if fam in scale:ee=[mean+scale[fam]*(e-mean) for e in prim]
    elif fam.startswith('grp'):
        k=int(fam[3:]);sr=sorted(prim);ee=[sum(sr[:k])/k]*k+[sum(sr[k:])/(n-k)]*(n-k)
    else:raise ValueError(fam)
    assert sum(ee)/n==mean and all(0<=x<=F(1,2) for x in ee)   # pooled mean matched exactly
    keep=[i for i,e in enumerate(ee) if e<=F(8,100)] if z['method'] in ('B','D') else list(range(8))
    assert keep==z['retained']
    return ee

'''
txt = txt[:a] + new_err + txt[b:]
rep("rows=json.loads((P/'exact_budgets.json').read_text());groups={};verified=0",
    "rows=[];groups={};verified=0\nfor fn in sorted(glob.glob(str(P/'exact_*.json'))):rows+=json.loads(open(fn).read())")
txt += '''
# ---- matched-statistics checks (independent of the sweep driver)
chosen={}
for key,zs in groups.items():
    chosen[key]=max(zs,key=lambda z:F(z['raw']))['ell']
# 1. the pooled analysis A is identical for every family at every common distance
byA={}
for (sc,src,L,N,pz,m),ell in chosen.items():
    if m=='A':byA.setdefault((src,L),set()).add(ell)
assert all(len(s)==1 for s in byA.values()),'A differs between families'
print('A identical across all',len(set(sc for (sc,*_) in chosen)),'families at',len(byA),'(source,distance) points: PASS',flush=True)
# 2. CSV integer keys equal the reconstructed best candidates
nrow=0
for fn in sorted(glob.glob(str(P/'matched_*_*.csv'))):
    for r in csv.DictReader(open(fn)):
        for m in 'ABCD':
            assert chosen[('matched_'+r['family'],r['source'],int(r['L_km']),10**12,0.5,m)]==int(r[m]);nrow+=1
print('Summary CSV integer keys vs reconstructed budgets:',nrow,'PASS',flush=True)
print('VERIFIED: reference-model arithmetic only; matched pooled mean (exact rational) and identical sector yields by construction.')
'''
open('verify_matched.py', 'w', encoding='utf-8').write(txt)
print('written')
