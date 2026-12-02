"""Solver-independent exact verification. Rebuild each score from the saved
certificate or SP analytic tangent; reconstruct acceptance, GEAT and EC.
Also verify the two pooled formula ceilings. Standard library only.
"""
import csv,json,sys
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P/'support'))
import verify_certificates as v
import phase6_finite_key as p6
O=P/'results';R=json.loads((O/'exact_records.json').read_text());cfg=R['config'];D=10**24
eta=F(17,200);pd=F(1,10**8);ee0=list(map(F,['.005','.01','.015','.022','.032','.045','.06','.08']));avg=sum(ee0)/8
cs={x['name']:x for x in R['certificates']};A=list(map(F,R['alpha_grid']));mu,ps,ga,gb,K,sig,pp,az,w=v.parameters(cfg);ax=ga*gb
assert (ga,gb,az,ax)==(F(1,2),F(1,2),F(1,4),F(1,4)) and len(cs)==len(R['certificates'])
for c in cs.values():v.verify(cfg,c)
print('Exact residual certificates:',len(cs),'PASS',flush=True)
@lru_cache(None)
def gains(m,e):
    L=v.point(1-eta) if m is None else v.expneg(m*eta)
    return v.add(v.scale(v.sub(v.point(1),L),e),v.scale(L,pd/2)),v.add(v.scale(v.sub(v.point(1),L),1-e),v.scale(L,pd/2)),v.scale(L,1-pd)
@lru_cache(None)
def data(src,profile,M,cap,gauge):
    es=ee0 if profile=='static' else [avg]*8; rows=[];ids=[]
    for i,e in enumerate(es):
        n=8//M;j=(i//n)*n;t=sum(es[j:j+n])/n
        if src=='SP':
            vals=[v.floor_grid(az/ax*(1+v.log2(t)[0]),D),v.floor_grid(az/ax*(1+v.log2(1-t)[0]),D),F(0),F(0)]
            prob=[v.scale(g,ax) for g in gains(None,e)]+[v.point(1-ax)];groups=[(ax,vals[:3]),(1-ax,vals[3:])];ids.append(None)
        else:
            name=f'{t}:{cap}:{gauge}';c=cs[name];_,_,lam,k=v.decode(c);vals=[];prob=[];groups=[];ids.append(name)
            for j,mm in enumerate(mu):
                z=[k+x/w[j] for x in lam[j]];vals+=z;prob += [v.scale(g,w[j]) for g in gains(mm,e)];groups.append((w[j],z))
            vals.append(k);prob.append(v.point(1-sum(w)));groups.append((1-sum(w),[k]))
        mean=v.isum(v.scale(p,x) for p,x in zip(prob,vals));a=sum(mean)/2
        hv=sum(v.scale(p,(x-a)**2)[1] for p,x in zip(prob,vals));rows.append((vals,groups,mean,hv))
    lo=min(min(r[0]) for r in rows);hi=max(max(r[0]) for r in rows);spread=hi-lo;honlo=sum(r[2][0] for r in rows)/8;honhi=sum(r[2][1] for r in rows)/8
    vup=min([spread**2/4]+[max(sum(wi*max((x-a)**2 for x in z) for wi,z in g) for _,g,_,_ in rows) for a in (F(0),(hi+lo)/2,(honlo+honhi)/2)])
    return dict(lo=lo,hi=hi,range=spread,var=vup,hon_lo=honlo,hon_hi=honhi,honvar=sum(r[3] for r in rows)/8),ids
@lru_cache(None)
def weight(src,N):
    pp=az*(ps[sig] if src=='WCP' else 1);m=mu[sig] if src=='WCP' else None;g=gains(m,avg)
    # For interval arithmetic, sum of per-sector upper endpoints can be slightly
    # higher than the upper endpoint at the exact average. Reconstruct each profile below.
    return pp
@lru_cache(None)
def leakage(src,profile,N):
    wt=weight(src,N);es=ee0 if profile=='static' else [avg]*8;m=mu[sig] if src=='WCP' else None
    gs=[gains(m,e) for e in es];kp=wt*sum(v.add(z[0],z[1])[1] for z in gs)/8;ep=wt*sum(z[0][1] for z in gs)/8
    k=min(N,p6.ceilint(N*kp+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_K)/2)));e=min(k,p6.ceilint(N*ep+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_E)/2)))
    h=F(1) if 2*e>k else p6.h2_hi(F(e,k)) if k else F(0)
    return p6.ceilint(k*h+v.log2(1/p6.EP_DEC)[1])
@lru_cache(None)
def finite_pen(N,a,r,var):return p6.geat_penalties(N,a,r,var)
def lower_sqrt(x):return F(isqrt(p6.floorint(x*D*D)),D)
def ceiling(src,N,ec):
    d=eta+(1-eta)*pd;e=(eta*avg+(1-eta)*pd/2)/d
    h=-e*v.log2(e)[1]-(1-e)*v.log2(1-e)[1];U=az*d*(1-h)
    if src=='WCP':U=ps[sig]*v.expneg(mu[sig])[1]*(mu[sig]*U+az*pd)
    L=v.log2(1/p6.EP_PA)[0];C=v.ln_1_to_2(F(2))[0]*(v.log2(F(5))[0]+lower_sqrt(F(2)))**2/2
    k=max(F(0),N*U-ec-2*lower_sqrt(N*C*L)-L-p6.ceilint(v.log2(1/p6.EP_EV)[0])+2)/N
    meat=max(F(0),U-F(ec,N)) # omit nonnegative PA/EV cost net of +2
    return U,k,meat
best={};tot=0
for z in R['all_budgets']:
    src=z['source'];profile=z['profile'];N=z['N'];M=z['M'];cap=z['cap'];g=z['gauge'];d,ids=data(src,profile,M,cap,g)
    for k,x in d.items():assert F(z[k])==x,(k,z['source'],z['M'])
    assert z['cert_ids']==ids
    J=z['J'];assert J==(4 if src=='SP' else 4*len(R['caps'])*3)
    L=p6.ln_hi(F(J)/p6.EP_AT);hmargin=v.ceil_grid(min(p6.sqrt_hi(2*d['honvar']*L/N)+2*d['range']*L/(3*N),d['range']*p6.sqrt_hi(L/(2*N))),D)
    h=v.floor_grid(d['hon_lo']-hmargin,D);assert F(z['h'])==h and F(z['margin'])==hmargin
    ec=leakage(src,profile,N);assert ec==z['ec'];ev=p6.ceilint(v.log2(1/p6.EP_EV)[1]);assert ev==z['ev']
    budgets=[]
    for a in A:
        p2,p3=finite_pen(N,a,d['range'],d['var']);pa=a/(a-1)*v.log2(1/p6.EP_PA)[1];budgets.append((N*h-p2-p3-ec-ev-pa+2,a,p2,p3,pa))
    raw,a,p2,p3,pa=max(budgets,key=lambda x:x[0]);assert all(F(z[k])==x for k,x in [('raw',raw),('alpha',a),('p2',p2),('p3',p3),('pa',pa)])
    assert max(0,p6.floorint(raw))==z['ell'];tot+=1
    key=profile,src,N,M
    if key not in best or raw>F(best[key]['raw']):best[key]=z
print('Rebuilt score/acceptance/leakage/GEAT budgets:',tot,'PASS; all',len(A),'alpha candidates each',flush=True)
assert len(best)==len(R['best_by_M'])
for z in R['best_by_M']:assert z==best[z['profile'],z['source'],z['N'],z['M']]
# Augment exactly the two comparison tables with the weaker but framework-general
# nominal weighted-Renyi ceiling. No author-code outputs are being fabricated.
count=0
for filename in ['Table_1_SinglePhoton_Security.csv','Table_2_DecoyState_Security.csv']:
    path=O/filename;rr=list(csv.DictReader(path.open()))
    for r in rr:
        profile,src,N=r['profile'],r['source'],int(r['N']);p=best[profile,src,N,1];s=max((best[profile,src,N,m] for m in (2,4,8)),key=lambda x:F(x['raw']))
        U,k,meat=ceiling(src,N,p['ec']);pr=F(p['ell'],N);sr=F(s['ell'],N)
        assert int(r['pooled_key_bits'])==p['ell'] and int(r['sector_key_bits'])==s['ell'] and int(r['sector_M'])==s['M'] and int(r['EC_bits'])==p['ec']==s['ec']
        assert F(r['pooled_rate'])<=pr and F(r['sector_rate'])<=sr and F(r['pooled_Kamin_Eq16_ceiling'])>=k and F(r['pooled_entropy_witness_upper'])>=U
        assert r['strict_ceiling_crossed']==str(sr>k) and pr<=k<=meat
        r['pooled_fixed_length_weighted_Renyi_nominal_ceiling']=v.dec(meat,15,True)
        r['sector_minus_weighted_Renyi_ceiling']=v.dec(sr-meat,15)
        r['strict_weighted_Renyi_ceiling_crossed']=str(sr>meat)
        if profile=='homogeneous':assert pr==sr
        count+=1
    with path.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rr[0]));wr.writeheader();wr.writerows(rr)
print('Matched table rows, both ceiling calculations, homogeneous controls:',count,'PASS',flush=True)
print('All arithmetic checks exact. This verifier does not certify actual hardware or reproduce external optimizers.',flush=True)
