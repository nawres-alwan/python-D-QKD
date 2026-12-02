"""Matched specialization of Kamin et al. v3, Eqs. (10),(11),(16).
Sector-blind vs sector-aware, with the same conservative analytic entropy model.
Improved honest acceptance via Bernstein; exact rational certificate checking.
No author-code reproduction. Upper bound on nominal-containing pooled Eq.16.
"""
import sys, csv, json, math, hashlib, platform
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'support'))
import phase8_benchmark as b
import verify_certificates as v
import phase6_finite_key as p6
O=P/'results';O.mkdir(exist_ok=True)
# Fixed candidate grid, chosen before examining observed protocol data.
CAPS=tuple(map(F,['.25','.5','1','2','5','10','20','50','100','200','500','1000']))
D=10**24; ETA=F(17,200); PD=F(1,10**8); ALL=tuple(range(8)); NS=b.NS
E=b.STATIC; GA=F(1,2); CFG=b.config(GA,10,('4/5','1/10','1/10'))
CFG['eta']=str(ETA)
ALPHAS=b.ALPHAS
@lru_cache(None)
def gains(mu,e):return b.gains(mu,v.point(ETA),e,PD)
@lru_cache(None)
def cert(anchor,cap,gauge):
    # Reuse float candidate generator, rederive exact lower intercept after shift.
    cc=b.cert(CFG,anchor,v.point(ETA),cap,PD); _,keep,lam,k=v.decode(cc)
    if gauge=='midrange':
        lam=[[x-(max(row)+min(row))/2 for x in row] for row in lam]
    elif gauge=='honest_center':
        mus,*_=v.parameters(CFG)
        lam=[[x-sum(row[o]*sum(gains(mu,anchor)[o])/2 for o in range(3)) for x in row] for mu,row in zip(mus,lam)]
    bound,*_=v.certificate_bound(CFG,anchor,keep,lam); k=v.floor_grid(bound,D)
    lo,hi=v.coefficients(CFG,k,lam)
    c={'name':f'{anchor}:{cap}:{gauge}','anchor':str(anchor),'keep':keep,'lambda_conditional':[[str(x) for x in row] for row in lam],'k_lower':str(k),'score_min':str(lo),'score_max':str(hi),'variance_upper':str((hi-lo)**2/4),'config':CFG,'cap':str(cap),'gauge':gauge,'solver_status':cc['solver_status']}
    v.verify(CFG,c); return c

def center_second(cells,probs,center):
    return sum(v.scale(p,(x-center)**2)[1] for x,p in zip(cells,probs))

def row_data(src,anchor,e,cap,gauge):
    mus,ps,ga,gb,K,sig,pp,aZ,w=v.parameters(CFG)
    if src=='SP':
        t=anchor; ax=ga*gb; ratio=aZ/ax
        be=v.floor_grid(ratio*(1+v.log2(t)[0]),D);bo=v.floor_grid(ratio*(1+v.log2(1-t)[0]),D)
        cells=[be,bo,F(0),F(0)]; probs=[v.scale(p,ax) for p in gains(None,e)]+[v.point(1-ax)]; groups=[(ax,cells[:3]),(1-ax,cells[3:])];cid=None
    else:
        c=cert(anchor,cap,gauge);_,keep,lam,k=v.decode(c)
        cells=[];probs=[];groups=[]
        for mu,wj,l in zip(mus,w,lam):
            z=[k+x/wj for x in l];cells+=z;probs += [v.scale(p,wj) for p in gains(mu,e)];groups.append((wj,z))
        cells.append(k);probs.append(v.point(1-sum(w)));groups.append((1-sum(w),[k]));cid=c['name']
    assert sum(p[0] for p in probs)<=1<=sum(p[1] for p in probs)
    mean=v.isum(v.scale(p,x) for p,x in zip(probs,cells)); center=sum(mean)/2
    honvar=center_second(cells,probs,center)
    # Variance is invariant to constant shifts. Bound per-round using any center.
    # Use GLOBAL center=0 here; group-specific center choices handled at aggregate.
    return dict(cells=cells,groups=groups,mean=mean,honvar=honvar,cid=cid)

@lru_cache(None)
def design(src,M,cap,gauge,profile):
    ee=E if profile=='static' else (sum(E)/8,)*8
    rows=[]
    for j in range(0,8,8//M):
        anchor=sum(ee[j:j+8//M])/(8//M)
        for e in ee[j:j+8//M]:rows.append(row_data(src,anchor,e,cap,gauge))
    lo=min(min(r['cells']) for r in rows);hi=max(max(r['cells']) for r in rows);spread=hi-lo
    # Uniform bound on Var over convex hull of round feasible score sets.
    # Use same center across all rows to cover mixtures too.
    ctrs=(F(0),(lo+hi)/2, sum(r['mean'][0]+r['mean'][1] for r in rows)/16)
    var=min(spread**2/4,*[max(sum(w*max((x-a)**2 for x in z) for w,z in r['groups']) for r in rows) for a in ctrs])
    return dict(lo=lo,hi=hi,range=spread,var=var,honvar=sum(r['honvar'] for r in rows)/8,hon_lo=sum(r['mean'][0] for r in rows)/8,hon_hi=sum(r['mean'][1] for r in rows)/8,cert_ids=[r['cid'] for r in rows])

@lru_cache(None)
def penalty(N,a,r,var):return p6.geat_penalties(N,a,r,var)
@lru_cache(None)
def pa(a):return a/(a-1)*v.log2(1/p6.EP_PA)[1]

def budget(N,a,ec,margin):
    h=v.floor_grid(a['hon_lo']-margin,D);ev=p6.ceilint(v.log2(1/p6.EP_EV)[1]);best=None
    for alpha in ALPHAS:
        p2,p3=penalty(N,alpha,a['range'],a['var']);p=pa(alpha);raw=N*h-p2-p3-ec-ev-p+2
        if best is None or raw>best[0]:best=(raw,alpha,p2,p3,p)
    raw,alpha,p2,p3,p=best
    return dict(h=h,margin=margin,raw=raw,alpha=alpha,p2=p2,p3=p3,pa=p,ev=ev,ec=ec,ell=max(0,p6.floorint(raw)))

def h2_lower(x):
    if x in (0,1):return F(0)
    return -x*v.log2(x)[1]-(1-x)*v.log2(1-x)[1]
def sqrt_lo(x):return F(isqrt(p6.floorint(x*D*D)),D)
def pooled_ceiling(src,profile,N,ec):
    # Witness: erasure with a basis-symmetric Pauli channel on detection.
    # Product bit/phase flips each with effective matched-basis error.
    # WCP n>=2 retain a photon, hence zero key entropy; vacuum term included.
    e=sum(E)/8; d=ETA+(1-ETA)*PD; u=ETA*e+(1-ETA)*PD/2; x=u/d
    assert 0<x<F(1,2) and 0<d<1
    U=F(1,4)*d*(1-h2_lower(x))
    if src=='WCP':
        mu=F(3,5);P0=v.expneg(mu)[1]; U=F(4,5)*(mu*P0*U+F(1,4)*P0*PD)
    # Kamin Eq.11 T <= - beta*ln2*V/2 at witness, after h<=f(qhon).
    # V >= (log2(5)+sqrt(2))^2, beta >= alpha-1, K>=0.
    # AM-GM removes alpha without any optimization/tolerance.
    L=v.log2(1/p6.EP_PA)[0]; ln2=v.ln_1_to_2(F(2))[0]; C=ln2*(v.log2(F(5))[0]+sqrt_lo(F(2)))**2/2
    mandatory=2*sqrt_lo(N*C*L)+L+p6.ceilint(v.log2(1/p6.EP_EV)[0])-2
    upper=max(F(0),N*U-ec-mandatory)
    return U,upper/N

def serial(d):return {k:str(x) if isinstance(x,F) else x for k,x in d.items()}
def fmt(x,n=15,upper=False):return v.dec(x,n,upper)
def dump(name,rows):
    with (O/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    all_rows=[];bestrows=[];full=[]
    for profile in ('static','homogeneous'):
      ee=E if profile=='static' else (sum(E)/8,)*8
      for src in ('SP','WCP'):
        args=[(M,cap,g) for M in (1,2,4,8) for cap in ((F(0),) if src=='SP' else CAPS) for g in (('none',) if src=='SP' else ('none','midrange','honest_center'))]
        # Same predeclared test family for all M; no post-run selection.
        designs={a:design(src,*a,profile) for a in args};J=len(designs)
        for N in NS:
          _,_,ec=b.ec_for(src,CFG,ee,v.point(ETA),PD,ALL,N,F(0));L=p6.ln_hi(F(J)/p6.EP_AT)
          winners={}
          for (M,cap,g),d in designs.items():
            # One-sided Bernstein: threshold sqrt(2 V L/N)+2 R L/(3 N)
            # also allow Hoeffding; deterministic min of margins, not data-dependent.
            bern=p6.sqrt_hi(2*d['honvar']*L/N)+2*d['range']*L/(3*N)
            hoe=d['range']*p6.sqrt_hi(L/(2*N));margin=v.ceil_grid(min(bern,hoe),D)
            z=budget(N,d,ec,margin); assert z['h']<=d['hon_lo'] and z['ell']<=N
            out={'profile':profile,'source':src,'N':N,'M':M,'cap':str(cap),'gauge':g,'J':J,**serial(d),**serial(z)};full.append(out)
            if M not in winners or z['raw']>F(winners[M]['raw']):winners[M]=out
          if profile=='homogeneous':assert len({r['ell'] for r in winners.values()})==1
          pooled=winners[1]; sect=max((winners[m] for m in (2,4,8)),key=lambda z:F(z['raw'])); U,upper=pooled_ceiling(src,profile,N,ec)
          pr=F(pooled['ell'],N);sr=F(sect['ell'],N);gap=sr-upper
          assert pr<=upper, ('pooled ceiling violation',src,profile,N,pr,upper)
          r=dict(profile=profile,source=src,N=N,pZ='0.5',distance_km=50,epsilon_reference='8e-9',retained_fraction='1',EC_bits=ec,pooled_M=1,sector_M=sect['M'],pooled_cap=pooled['cap'],sector_cap=sect['cap'],pooled_gauge=pooled['gauge'],sector_gauge=sect['gauge'],pooled_h_lower=fmt(F(pooled['h'])),sector_h_lower=fmt(F(sect['h'])),pooled_rate=fmt(pr),sector_rate=fmt(sr),relative_gain_percent=fmt(100*(sr-pr)/pr,8) if pr else 'NA',pooled_entropy_witness_upper=fmt(U,15,True),pooled_Kamin_Eq16_ceiling=fmt(upper,15,True),sector_minus_ceiling=fmt(gap),strict_ceiling_crossed=bool(gap>0),pooled_key_bits=pooled['ell'],sector_key_bits=sect['ell'],pooled_alpha=pooled['alpha'],sector_alpha=sect['alpha'])
          all_rows.append(r);bestrows.extend(winners.values());print(profile,src,N,pr.numerator/pr.denominator,sr.numerator/sr.denominator,sect['M'],float(upper),gap>0,flush=True)
    dump('Table_1_SinglePhoton_Security.csv',[r for r in all_rows if r['source']=='SP']);dump('Table_2_DecoyState_Security.csv',[r for r in all_rows if r['source']=='WCP'])
    cs={c['name']:c for c in []}
    # Collect certificates directly from fixed design grid, including all unsuccessful bounds.
    for profile in ('static','homogeneous'):
      ee=E if profile=='static' else (sum(E)/8,)*8
      for M in (1,2,4,8):
        for j in range(0,8,8//M):
          anchor=sum(ee[j:j+8//M])/(8//M)
          for cap in CAPS:
            for g in ('none','midrange','honest_center'):
              c=cert(anchor,cap,g);cs[c['name']]=c
    for c in cs.values():v.verify(CFG,c)
    (O/'exact_records.json').write_text(json.dumps({'config':CFG,'caps':list(map(str,CAPS)),'alpha_grid':list(map(str,ALPHAS)),'all_budgets':full,'best_by_M':bestrows,'certificates':list(cs.values())},indent=2)+'\n')
    print('EXACT certificates',len(cs),'candidate budgets',len(full),'best-by-M rows',len(bestrows),'matched comparisons',len(all_rows),flush=True)
    print('No external solver implementation reproduced; nominal-containing pooled formula ceiling only.',flush=True)
if __name__=='__main__':main()
