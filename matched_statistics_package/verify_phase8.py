"""Independent, standard-library-only verification of saved Phase 8 budgets.
No LP solver, no use of candidate generator. Verifies residual certificates,
score reconstruction, exact rates, acceptance, leakage and finite-size terms.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import isqrt
import json,csv
import verify_certificates as v
import phase6_finite_key as p6
P=Path(__file__).resolve().parent/'results'; C=json.loads((P/'benchmark_config.json').read_text()); A=list(map(F,C['alpha_grid'])); D=10**24
cs={c['name']:c for c in json.loads((P/'decoy_certificates.json').read_text())}
static=tuple(map(F,['.005','.01','.015','.022','.032','.045','.06','.08']));avg=sum(static)/8
@lru_cache(None)
def eta(L):
    # Independently check interval with integer comparisons, using 30 digit decimal bisection.
    d=10**30; target=10**(1500-L); l=0;u=d+1
    while u-l>1:
        m=(l+u)//2
        if m**50<=target:l=m
        else:u=m
    return F(17,20)*F(l,d),F(17,20)*F(l if l**50==target else l+1,d)
@lru_cache(None)
def loss(mu,et):return v.expneg(mu*et[1])[0],v.expneg(mu*et[0])[1]
def gain(mu,et,e,pd):
    l=loss(mu,et) if mu is not None else v.sub(v.point(1),et);s=v.sub(v.point(1),l);d=v.scale(l,pd/2)
    return v.add(v.scale(s,e),d),v.add(v.scale(s,1-e),d),v.scale(l,1-pd)
def err_profile(z):
    sc=z['scenario'];L=z['L_km']
    if sc.startswith('dynamic_'):
        prof=C['profiles'][sc.split('_')[1]];raw=[F(x)+F(y)*L for x,y in zip(prof['e0'],prof['kappa'])]
        keep=[i for i,e in enumerate(raw) if e<=F(8,100)] if z['method'] in ('B','D') else list(range(8));assert keep==z['retained']
        return [min(F(1,2),max(F(0),e)) for e in raw]
    assert z['retained']==list(range(8));return (avg,)*8 if sc=='homogeneous' else static

def h2_bounds(x):
    if x in (0,1):return v.point(0)
    return v.add(v.scale(v.log2(x),-x),v.scale(v.log2(1-x),-(1-x)))
@lru_cache(None)
def penalties(N,a,span,var):
    # Exact outward upper bound used by Phase 6, derived from Kamin Eq.(11).
    b=(a-1)/(2-a);lnlo,lnhi=v.ln_1_to_2(F(2));V=(v.log2(F(5))[1]+p6.sqrt_hi(2+var))**2;d=1+span
    K=(2-a)**3/(6*(3-2*a)**3*lnlo)*F(2)**p6.ceilint(b*d)*((d+4)*lnhi)**3
    return N*b*lnhi*V/2,N*b*b*K

for c in cs.values():v.verify(c['config'],c)
print('Exact residual certificates:',len(cs),'PASS',flush=True)
rows=json.loads((P/'exact_budgets.json').read_text());groups={};verified=0
for z in rows:
    N=z['N'];L=z['L_km'];ga=F(z['pX_A']);gb=F(z['pX_B']);ax=ga*gb;az=(1-ga)*(1-gb);pd=F(z['pd']);et=eta(L);ee=err_profile(z);ret=z['retained'];drift=F(z['drift']);M=z['M'];mu=list(map(F,C['mu']));ps=list(map(F,z['p_mu']));w=[p*ax for p in ps]
    scells=[];m2=[];vals=[];Bs=[];Gs=[]
    for i,ident in enumerate(z['cert_ids']):
        if i not in ret:
            assert ident is None;scells.append([F(0)]);m2.append(F(0));vals.append(v.point(0));Bs.append(F(0));Gs.append(F(0));continue
        gidx=[j for j in ret if j//(8//M)==i//(8//M)];anchor=max(F(1,10**8),min(F(1,2),sum(ee[j] for j in gidx)/len(gidx)))
        if z['source']=='SP':
            _,t,be,bo=ident.split(':');assert F(t)==anchor;be,bo=F(be),F(bo)
            assert be==v.floor_grid(az/ax*(1+v.log2(anchor)[0]),D) and bo==v.floor_grid(az/ax*(1+v.log2(1-anchor)[0]),D)
            gg=gain(None,et,ee[i],pd);scells.append([F(0),be,bo]);m2.append(ax*max(be*be,bo*bo));vals.append(v.scale(v.add(v.scale(gg[0],be),v.scale(gg[1],bo)),ax));Bs.append(F(0));Gs.append(F(0))
        else:
            c=cs[ident];t,r,lam,k=v.decode(c);cfg=c['config'];assert t==anchor and list(map(F,cfg['intensities']))==mu and list(map(F,cfg['intensity_probs']))==ps and F(cfg['gamma_A'])==ga and F(cfg['gamma_B'])==gb and int(cfg['K'])==z['K'] and tuple(map(F,c['nominal_eta_interval']))==et and F(c['pd'])==pd and F(c['cap'])==F(z['cap'])
            cell=[[k+l/ww for l in row] for row,ww in zip(lam,w)];scells.append([k]+[x for row in cell for x in row]);m2.append((1-sum(w))*k*k+sum(ww*max(x*x for x in row) for ww,row in zip(w,cell)));vals.append(v.evaluate(k,lam,[gain(mm,et,ee[i],pd) for mm in mu]));G=sum(mm*drift*(max(row)-min(row)) for mm,row in zip(mu,lam));Gs.append(G);Bs.append(G+r*ps[0]*az*mu[0]*drift)
    span=max(max(c) for c in scells)-min(min(c) for c in scells);var=min(span**2/4,max(m2));hon=v.scale(v.isum(vals),F(1,8));B=max(Bs);G=sum(Gs)/8
    assert span==F(z['range']) and var==F(z['var']) and hon==(F(z['hon_lo']),F(z['hon_hi'])) and B==F(z['robust_entropy_shift']) and G==F(z['honest_drift_shift'])
    margin=v.ceil_grid(span*p6.sqrt_hi(p6.ln_hi(F(z['J'])/p6.EP_AT)/(2*N)),D);h=v.floor_grid(hon[0]-margin-G-B,D);assert margin==F(z['margin']) and h==F(z['h'])
    # Independent cap reconstruction from the honest joint keep/error probabilities.
    weight=az*(ps[0] if z['source']=='WCP' else 1);gg=[gain(mu[0] if z['source']=='WCP' else None,et,ee[i],pd) for i in ret];ex=weight*len(ret)/8*mu[0]*drift if z['source']=='WCP' else F(0)
    kp=min(F(1),weight*sum((v.add(x[0],x[1])[1] for x in gg),F(0))/8+ex);ep=min(kp,weight*sum((x[0][1] for x in gg),F(0))/8+ex)
    if ret:
        km=min(N,p6.ceilint(N*kp+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_K)/2)));em=min(km,p6.ceilint(N*ep+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_E)/2)));hb=F(1) if 2*em>km else min(F(1),h2_bounds(F(em,km))[1]) if km else F(0);ec=p6.ceilint(km*hb+v.log2(1/p6.EP_DEC)[1])
    else:km=em=ec=0
    assert (km,em,ec)==(z['kmax'],z['emax'],z['ec'])
    al=F(z['alpha']);assert al in A;s,t=penalties(N,al,span,var);ev=p6.ceilint(v.log2(1/p6.EP_EV)[1]);pa=al/(al-1)*v.log2(1/p6.EP_PA)[1];raw=N*h-s-t-ec-ev-pa+2
    assert (s,t,pa,ev,raw)==(F(z['p2']),F(z['p3']),F(z['pa']),z['ev'],F(z['raw'])) and max(0,p6.floorint(raw))==z['ell']
    # Check all alpha candidates, not only the reported one.
    for a in A:
        pp2,pp3=penalties(N,a,span,var);assert raw>=N*h-pp2-pp3-ec-ev-a/(a-1)*v.log2(1/p6.EP_PA)[1]+2
    key=(z['scenario'],z['source'],L,N,float(1-ga),z['method']);groups.setdefault(key,[]).append(z);verified+=1
print('Reconstructed exact budgets and all alpha choices:',verified,'PASS',flush=True)
for r in csv.DictReader((P/'finite_key_grid.csv').open()):
    key=(r['scenario'],r['source'],int(r['distance_km']),int(r['N']),float(r['pZ']),r['configuration']);zz=max(groups[key],key=lambda z:F(z['raw']));assert zz['ell']==int(r['secure_key_bits']) and zz['cap']==r['cap'] and r['rate_bits_per_emitted_round']==v.dec(F(zz['ell'],zz['N']),15)
print('Selected-rate CSV rows:',len(groups),'PASS',flush=True)
# Direct exact Jensen audit of the manuscript static profile.
gap=v.sub(h2_bounds(avg),v.scale(v.isum(h2_bounds(e) for e in static),F(1,8)));var=sum((e-avg)**2 for e in static)/8;lower=v.div(v.point(2*var),v.ln_1_to_2(F(2)))
assert gap[0]>=lower[1]
print('Static mean:',v.dec(avg,10),'Jensen gap:',v.dec(gap[0],12),v.dec(gap[1],12,True),'strong-concavity term:',v.dec(lower[0],12),v.dec(lower[1],12,True))
print('VERIFIED: reference-model arithmetic only; no physical certificate or historical solver reproduction.')
# Independently check the replay witnesses from their saved rational multipliers.
W=json.loads((P/'legacy_coverage_witnesses.json').read_text())
for z in W:
    cfg=z['config'];mu,ps,ga,gb,K,sig,pp,az,w=v.parameters(cfg);gs=[[(F(a),F(b)) for a,b in row] for row in z['gains']]
    for name in ('detection','upper'):
        c=z[name];cost=list(map(F,c['cost']));lam=[list(map(F,row)) for row in c['lambda']];parts=[]
        for n in range(K+1):
            a=[v.sub(v.point(cost[o] if n==1 else 0),v.isum(v.scale(pp[j][0][n],lam[j][o]) for j in range(len(mu))))[0] for o in range(3)]
            parts.append(min((a[0]+a[1])/2,a[2]) if n==0 else min(a))
        kk=sum(parts,F(0))+sum((v.scale(pp[j][1],-max(lam[j]))[0] for j in range(len(mu))),F(0))
        bb=v.evaluate(kk,lam,gs)[0];assert kk==F(c['intercept']) and bb==F(c['lower']) and bb>=0
    assert F(z['detection']['lower'])>0 and list(map(F,z['upper']['cost']))==[F(z['t'])-1,F(z['t']),F(0)] and F(z['t'])>=F(z['truth'][1])
print('Archived coverage replay witnesses:',len(W),'PASS',flush=True)
