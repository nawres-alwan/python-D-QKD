"""Phase 8: reproducible reference-model GEAT benchmarks; exact rational
certification of LP candidates and finite-key budgets. No laboratory data.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import csv,json,hashlib,platform,math
import numpy as np
import scipy
from scipy.optimize import linprog
import verify_certificates as v
import phase6_finite_key as p6
import os
ROOT=Path(__file__).resolve().parents[2]/'numerics'/'reference'/'phase8'; OUT=Path(os.environ.get('OUTDIR',str(ROOT/'results'))); OUT.mkdir(parents=True,exist_ok=True)
D=10**24; CAPS=tuple(map(F,['.25','.5','1','2','5','10'])); NS=(10**8,10**10,10**12,10**14)
STATIC=tuple(map(F,['.005','.01','.015','.022','.032','.045','.06','.08'])); AVG=sum(STATIC)/8
ALPHAS=tuple(sorted({F(1)+F(i,10**k) for k in range(1,13) for i in (1,2,5) if F(i,10**k)<F(1,2)}|{F(13,10),F(14,10)}))
PD=F(1,10**8); E_KEEP=F(8,100); ALL=tuple(range(8))
_W=os.environ.get('SECTOR_WEIGHTS'); WEIGHTS=tuple(F(x) for x in _W.split(',')) if _W else (F(1,8),)*8
assert len(WEIGHTS)==8 and sum(WEIGHTS)==1 and all(w>0 for w in WEIGHTS)
ANCHOR=os.environ.get('ANCHOR','weighted')
def aggregate_w(rows):
    lo=min(r[0] for r in rows); hi=max(r[1] for r in rows); spread=hi-lo
    return {'min':lo,'max':hi,'range':spread,'var':min(spread**2/4,max(r[2] for r in rows)),
            'hon_lo':sum(w*r[3] for w,r in zip(WEIGHTS,rows)),'hon_hi':sum(w*r[4] for w,r in zip(WEIGHTS,rows))}
oldval={r['check']:r for r in csv.DictReader((ROOT/'inputs/table_07_validation.csv').open())}
profiles={}
for name,key in [('local','profile_local_production'),('github','github_dynamic_profile_conflict')]:
    a=json.loads(oldval[key]['computed_value'],parse_float=F); profiles[name]=(tuple(map(F,a['e0'])),tuple(map(F,a['kappa'])))
CONFIG={'distance_grid_km':list(range(0,201,10)),'boundary_refinement_km':1,'caps':list(map(str,CAPS)), 'alpha_grid':list(map(str,ALPHAS)), 'N':list(NS),'sector_weights':[str(w) for w in WEIGHTS],'fiber_attenuation_dB_per_km':'1/5','detector_efficiency':'17/20','effective_background':str(PD),'basis_primary':'pX_A=pX_B=1/2','basis_sensitivity':'pX_A=pX_B=1/20 at static 50 km','mu':['3/5','1/10','1/1000'],'p_mu':['4/5','1/10','1/10'],'K':10,'selection_rule':'retain exactly m with unclipped calibrated signal flip e0_m+kappa_m*L <= 0.08; B,D identical','error_rule':'clip signal flip to [0,1/2] in honest model only; no restriction on Eve','profiles':{k:{'e0':list(map(str,a)),'kappa':list(map(str,b))} for k,(a,b) in profiles.items()},'dark_model':'surviving signal flips with e; otherwise background probability PD gives uniform bit. Effective total background, not physical gate calibration.','acceptance':'common intersection of all candidate score tests per scenario/source/N; independent honest rounds only; no IID assumption on Eve','selection_timing':'all choices and lengths fixed before run, never selected from protocol data','reconciliation':'Phase 6 universal-hash syndrome and exhaustive decoder; common per retained set','security':'ideal sequential reference only; physical reduction, timing and real authentication not certified','eps_reference':str(p6.EP_PA+p6.EP_EV),'honest_abort_bound':str(p6.EP_AT+p6.EP_K+p6.EP_E+p6.EP_DEC)}
(OUT/'benchmark_config.json').write_text(json.dumps(CONFIG,indent=2)+'\n')

@lru_cache(None)
def channel_eta(L):
    # Rational enclosure of 10^(-L/50), by exact integer root comparisons.
    assert type(L)==int and 0<=L<=200
    d=10**30; target=10**(1500-L); lo=0; hi=d+1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**50<=target:lo=m
        else:hi=m
    assert lo**50<=target<(lo+1)**50
    return F(lo,d),F(lo if lo**50==target else lo+1,d)
@lru_cache(None)
def exp_loss(mu,eta):return v.expneg(mu*eta[1])[0],v.expneg(mu*eta[0])[1]
def gains(mu,eta,e,pd):
    lost=exp_loss(mu,eta) if mu is not None else v.sub(v.point(1),eta)
    sig=v.sub(v.point(1),lost); bg=v.scale(lost,pd)
    return v.add(v.scale(sig,e),v.scale(bg,F(1,2))),v.add(v.scale(sig,1-e),v.scale(bg,F(1,2))),v.scale(lost,1-pd)
def config(ga,K,ps):return dict(intensities=CONFIG['mu'],intensity_probs=list(ps),gamma_A=str(ga),gamma_B=str(ga),signal_index=0,K=K)

def propose(cfg,anchor,gs,cap,cost=None):
    # Float optimizer only proposes multipliers; all resulting intercepts verified below.
    mus,ps,ga,gb,K,sig,pp,aZ,w=v.parameters(cfg); M=len(mus)
    cc=v.cost_intervals(cfg,anchor,1) if cost is None else cost
    L=2*M; size=L+K+1+M; C=np.zeros(size); A=[]; rhs=[]
    mid=lambda z:float(sum(z)/2)
    for j in range(M):C[2*j:2*j+2]=[-mid(g) for g in gs[j][:2]]
    C[L:L+K+1]=-1
    for j in range(M):C[L+K+1+j]=-mid(pp[j][1])
    for n in range(K+1):
        for a,b in ([(.5,.5),(0,0)] if n==0 else [(1,0),(0,1),(0,0)]):
            row=np.zeros(size);row[L+n]=1
            for j in range(M):row[2*j:2*j+2]=mid(pp[j][0][n])*np.array([a,b])
            A.append(row);rhs.append(a*mid(cc[0])+b*mid(cc[1]) if n==1 else 0.)
    for j in range(M):
        for o in range(3):
            row=np.zeros(size);row[L+K+1+j]=1
            if o<2:row[2*j+o]=1
            A.append(row);rhs.append(0.)
    B=float(cap);res=linprog(C,A_ub=A,b_ub=rhs,bounds=[(-B,B)]*L+[(None,None)]*(K+1)+[(-B,0)]*M,method='highs')
    if not res.success:return [[F(0)]*3 for _ in mus],f'FALLBACK:{res.status}:{res.message}'
    return [[max(-cap,min(cap,F(f'{res.x[2*j+o]:.12f}'))) for o in (0,1)]+[F(0)] for j in range(M)],'LP_CANDIDATE'

certs={}; counts={'verified_certificates':0,'solver_fallbacks':0,'key_budget_checks':0,'plob_checks':0}
def cert(cfg,anchor,eta,cap,pd):
    anchor=max(F(1,10**8),min(F(1,2),anchor))
    ident=hashlib.sha256(repr((json.dumps(cfg,sort_keys=True),anchor,eta,cap,pd)).encode()).hexdigest()[:20]
    if ident in certs:return certs[ident]
    mus,*_=v.parameters(cfg);gs=[gains(mu,eta,anchor,pd) for mu in mus]
    lam,stat=propose(cfg,anchor,gs,cap)
    bound,*_=v.certificate_bound(cfg,anchor,1,lam);k=v.floor_grid(bound,D);keep=1
    if v.evaluate(k,lam,gs)[0]<0:
        lam=[[F(0)]*3 for _ in mus];k=F(0);keep=0;stat+=';ZERO_FUNCTION'
    lo,hi=v.coefficients(cfg,k,lam)
    c={'name':ident,'anchor':str(anchor),'keep':keep,'lambda_conditional':[[str(x) for x in row] for row in lam],'k_lower':str(k),'score_min':str(lo),'score_max':str(hi),'variance_upper':str((hi-lo)**2/4),'config':cfg,'nominal_eta_interval':list(map(str,eta)),'cap':str(cap),'pd':str(pd),'solver_status':stat}
    v.verify(cfg,c);counts['verified_certificates']+=1;counts['solver_fallbacks']+=int(stat.startswith('FALLBACK'));certs[ident]=c;return c

def score_row(source,cfg,a,e,eta,pd,cap):
    mus,ps,ga,gb,K,sig,pp,aZ,w=v.parameters(cfg)
    if source=='SP':
        t=max(F(1,10**8),min(F(1,2),a));ratio=aZ/(ga*gb)
        be=v.floor_grid(ratio*(1+v.log2(t)[0]),D);bo=v.floor_grid(ratio*(1+v.log2(1-t)[0]),D)
        g=gains(None,eta,e,pd);hv=v.scale(v.add(v.scale(g[0],be),v.scale(g[1],bo)),ga*gb)
        return min(F(0),be,bo),max(F(0),be,bo),ga*gb*max(be**2,bo**2),hv[0],hv[1],f'SP:{t}:{be}:{bo}'
    c=cert(cfg,a,eta,cap,pd);lo,hi,m2=p6.full_cell_data(cfg,c);_,_,lam,k=v.decode(c)
    hv=v.evaluate(k,lam,[gains(mu,eta,e,pd) for mu in mus]);return lo,hi,m2,hv[0],hv[1],c['name']
def design(source,cfg,ee,eta,pd,ret,M,cap):
    ans=[(F(0),)*5+(None,) for _ in ALL]
    for j in range(0,8,8//M):
        group=[i for i in ret if j<=i<j+8//M]
        if group:
            a=(sum(WEIGHTS[i]*ee[i] for i in group)/sum(WEIGHTS[i] for i in group)) if ANCHOR=='weighted' else sum(ee[i] for i in group)/len(group)
            for i in group:ans[i]=score_row(source,cfg,a,ee[i],eta,pd,cap)
    out=aggregate_w([a[:5] for a in ans]);out['cert_ids']=[a[5] for a in ans];return out

def ec_for(source,cfg,ee,eta,pd,ret,N,drift):
    mus,ps,ga,gb,K,sig,pp,aZ,w=v.parameters(cfg);weight=aZ*(ps[sig] if source=='WCP' else 1);mu=mus[sig] if source=='WCP' else None
    gs=[gains(mu,eta,ee[i],pd) for i in ret]
    kp=weight*sum((WEIGHTS[i]*v.add(g[0],g[1])[1] for i,g in zip(ret,gs)),F(0));ep=weight*sum((WEIGHTS[i]*g[0][1] for i,g in zip(ret,gs)),F(0))
    if source=='WCP' and drift:
        extra=weight*sum(WEIGHTS[i] for i in ret)*mus[sig]*drift;kp=min(F(1),kp+extra);ep=min(kp,ep+extra)
    if not ret:return 0,0,0
    kmax=min(N,p6.ceilint(N*kp+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_K)/2)))
    emax=min(kmax,p6.ceilint(N*ep+p6.sqrt_hi(N*p6.ln_hi(1/p6.EP_E)/2)))
    h=F(1) if 2*emax>kmax else p6.h2_hi(F(emax,kmax)) if kmax else F(0)
    return kmax,emax,p6.ceilint(kmax*h+v.log2(1/p6.EP_DEC)[1])

@lru_cache(None)
def penalties(N,a,r,var):return p6.geat_penalties(N,a,r,var)
def best_budget(N,h,r,var,ec):
    ev=p6.ceilint(v.log2(1/p6.EP_EV)[1]);best=None
    for a in ALPHAS:
        s,t=penalties(N,a,r,var);pa=a/(a-1)*v.log2(1/p6.EP_PA)[1];raw=N*h-s-t-ec-ev-pa+2
        if best is None or raw>best[0]:best=raw,a,s,t,pa,ev
    return best

def robust_shift(cfg,a,drift):
    mus,ps,ga,gb,K,sig,pp,aZ,w=v.parameters(cfg);Bs=[];Gs=[]
    for ident in a['cert_ids']:
        if ident is None:Bs.append(F(0));Gs.append(F(0));continue
        _,keep,lam,k=v.decode(certs[ident]);g=sum(mu*drift*(max(row)-min(row)) for mu,row in zip(mus,lam));Gs.append(g);Bs.append(g+keep*ps[sig]*aZ*mus[sig]*drift)
    return max(Bs),sum(w*g for w,g in zip(WEIGHTS,Gs))

rows=[];exact=[];effects=[]
def evaluate_case(scenario,L,ee,kept,source,ga=F(1,2),Nvals=NS,mode='abcd',pd=PD,K=10,drift=F(0),ps=('4/5','1/10','1/10')):
    cfg=config(ga,K,ps);eta=v.scale(channel_eta(L),F(17,20))
    methods={'A':(ALL,1),'B':(kept,1),'C':(ALL,8),'D':(kept,8)} if mode=='abcd' else {f'M{m}':(ALL,m) for m in (1,2,4,8)}
    caps=(F(0),) if source=='SP' else CAPS
    ds={(m,cap):design(source,cfg,ee,eta,pd,ret,M,cap) for m,(ret,M) in methods.items() for cap in caps};J=len(ds)
    for N in Nvals:
        assert N%8==0
        ecbs={ret:ec_for(source,cfg,ee,eta,pd,ret,N,drift) for ret,M in methods.values()};candidates={}
        for (m,cap),a in ds.items():
            ret,M=methods[m];kmax,emax,ec=ecbs[ret];B,G=robust_shift(cfg,a,drift) if drift else (F(0),F(0))
            margin=v.ceil_grid(a['range']*p6.sqrt_hi(p6.ln_hi(F(J)/p6.EP_AT)/(2*N)),D);h=v.floor_grid(a['hon_lo']-margin-G-B,D)
            raw,alpha,s,t,pa,ev=best_budget(N,h,a['range'],a['var'],ec);ell=max(0,p6.floorint(raw));counts['key_budget_checks']+=1
            assert raw<=N*h and h<=a['hon_lo'] and ell<=N and (not ell or F(ell)<=raw)
            ploblo=-v.log2(1-channel_eta(L)[0])[1] if L else None
            if L:assert F(ell,N)<=ploblo;counts['plob_checks']+=1
            z={'scenario':scenario,'source':source,'L_km':L,'N':N,'pX_A':str(ga),'pX_B':str(ga),'p_mu':list(ps),'pd':str(pd),'K':K,'drift':str(drift),'method':m,'M':M,'retained':list(ret),'cap':str(cap),'alpha':str(alpha),'J':J,'h':str(h),'hon_lo':str(a['hon_lo']),'hon_hi':str(a['hon_hi']),'range':str(a['range']),'var':str(a['var']),'margin':str(margin),'robust_entropy_shift':str(B),'honest_drift_shift':str(G),'ec':ec,'kmax':kmax,'emax':emax,'p2':str(s),'p3':str(t),'pa':str(pa),'ev':ev,'raw':str(raw),'ell':ell,'plob_lower':str(ploblo) if ploblo is not None else 'infinite','cert_ids':a['cert_ids']}
            exact.append(z);candidates[(m,cap)]=z
        chosen={}
        for m,(ret,M) in methods.items():
            z=max((candidates[(m,cap)] for cap in caps),key=lambda z:F(z['raw']));chosen[m]=z
            rows.append(dict(scenario=scenario,source=source,distance_km=L,N=N,pZ=float(1-ga),K=K,dark_background=float(pd),relative_intensity_radius=float(drift),configuration=m,M=M,retained_indices=';'.join(map(str,ret)),retained_fraction=len(ret)/8,cap=z['cap'],alpha=float(F(z['alpha'])),acceptance_h_lower=v.dec(F(z['h']),15),honest_entropy_lower=v.dec(F(z['hon_lo']),15),EC_bits=z['ec'],GEAT_penalty_upper_bits=p6.ceilint(F(z['p2'])+F(z['p3'])),PA_EV_penalty_upper_bits=p6.ceilint(F(z['pa']))+z['ev'],secure_key_bits=z['ell'],rate_bits_per_emitted_round=v.dec(F(z['ell'],N),15),epsilon_reference=str(p6.EP_PA+p6.EP_EV),honest_abort_upper=str(p6.EP_AT+p6.EP_K+p6.EP_E+p6.EP_DEC) if z['ell'] else '1',status='POSITIVE_REFERENCE_BOUND' if z['ell'] else 'NO_POSITIVE_BOUND',plob_lower_bits_per_mode=v.dec(ploblo,15) if L else 'infinite'))
        if mode=='abcd':
            a,b,c,d=[chosen[m]['ell'] for m in 'ABCD'];assert chosen['B']['retained']==chosen['D']['retained'] and chosen['B']['ec']==chosen['D']['ec'] and chosen['A']['ec']==chosen['C']['ec'];assert d-a==(d-b)+(b-a)==(d-c)+(c-a)
            effects.append(dict(scenario=scenario,source=source,distance_km=L,N=N,pZ=float(1-ga),retained_indices=';'.join(map(str,kept)),A=a,B=b,C=c,D=d,C_minus_A=c-a,D_minus_B=d-b,B_minus_A=b-a,D_minus_C=d-c,D_minus_A=d-a,condition_only_percent_all=float(F(100*(c-a),a)) if a else 'NA',condition_only_percent_selected=float(F(100*(d-b),b)) if b else 'NA'))
        elif len(set(ee))==1:assert len({z['ell'] for z in chosen.values()})==1
    return chosen

def dump_csv(name,data):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def main():
    prev=json.loads((ROOT/'inputs/phase5_certificates.json').read_text())
    for c in prev['certificates']:v.verify(prev['config'],c)
    print('Inherited exact certificates:',len(prev['certificates']),'PASS',flush=True)
    for src in ('SP','WCP'):
        for label,ee in [('static',STATIC),('homogeneous',(AVG,)*8)]:evaluate_case(label,50,ee,ALL,src,mode='partition')
        evaluate_case('static_biased',50,STATIC,ALL,src,ga=F(1,20),mode='partition',Nvals=(10**12,))
    reaches=[]
    for profile,(e0,kappa) in profiles.items():
        for src in ('SP','WCP'):
            result={}
            def run(L):
                raw=tuple(e+k*L for e,k in zip(e0,kappa));ee=tuple(min(F(1,2),max(F(0),e)) for e in raw);keep=tuple(i for i,e in enumerate(raw) if e<=E_KEEP)
                result[L]=evaluate_case('dynamic_'+profile,L,ee,keep,src,Nvals=(10**12,))
            for L in range(0,201,10):run(L)
            targets=set()
            for L in range(0,200,10):
                if any((result[L][m]['ell']>0)!=(result[L+10][m]['ell']>0) for m in 'ABCD'):targets.update(range(L+1,L+10))
            for L in sorted(targets):run(L)
            for m in 'ABCD':
                pos=[L for L,z in result.items() if z[m]['ell']>0];last=max(pos) if pos else None;nxt=min((L for L in result if last is not None and L>last and result[L][m]['ell']==0),default=None)
                reaches.append(dict(profile=profile,source=src,configuration=m,N=10**12,largest_tested_positive_km=last if last is not None else 'NA',next_tested_zero_km=nxt if nxt is not None else 'NA',local_spacing_km=nxt-last if nxt is not None else 'NA',evaluated_distances=len(result),scope='largest sampled positive point, not a continuous/global upper reach'))
            print('distance sweep',profile,src,'points',len(result),[(r['configuration'],r['largest_tested_positive_km']) for r in reaches[-4:]],flush=True)
            dump_csv('finite_key_grid.csv',rows);dump_csv('selection_conditioning.csv',effects);dump_csv('sampled_reaches.csv',reaches)
    for K in (6,14):evaluate_case(f'cutoff_{K}',50,STATIC,ALL,'WCP',K=K,mode='partition',Nvals=(10**12,))
    for d in (F(1,10000),F(1,1000)):evaluate_case('robust_'+str(d),50,STATIC,ALL,'WCP',drift=d,mode='partition',Nvals=(10**12,))
    dump_csv('finite_key_grid.csv',rows);dump_csv('selection_conditioning.csv',effects);dump_csv('sampled_reaches.csv',reaches)
    (OUT/'exact_budgets.json').write_text(json.dumps(exact,indent=2)+'\n');(OUT/'decoy_certificates.json').write_text(json.dumps(list(certs.values()),indent=2)+'\n')
    for c in certs.values():v.verify(c['config'],c)
    print('New certificates reverified:',len(certs),'PASS',flush=True);print('Counters:',counts,'candidate rows:',len(exact),'best rows:',len(rows),flush=True);print('Software:',platform.python_version(),np.__version__,scipy.__version__,flush=True);print('Matched EC, 2x2 identities, homogeneous equality, PLOB: PASS. No actual-device certification or exact original Fig.2 reproduction.',flush=True)
if __name__=='__main__':main()
