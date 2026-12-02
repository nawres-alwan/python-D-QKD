"""Phase 6: independently verified Phase 5 tradeoffs, conservative GEAT Eq. (10)-(16)
and an explicit honest-completeness/reconciliation construction. Standard library only.
All security-relevant numbers are exact fractions or outward bounds. The simulated
honest source/receiver is the ideal Phase 5 model, NOT the original Fig. 2 model.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv, json, hashlib, sys
from verify_certificates import (verify, decode, parameters, honest_gains,
    floor_grid, ceil_grid, dec, point, log2, ln_1_to_2, mul, scale, add,
    sub, isum, expneg, evaluate)

HERE=Path(__file__).resolve().parent
EP_PA=EP_EV=F(4,10**9)
EP_AT=F(5,10**4)
EP_K=EP_E=EP_DEC=F(1,10**4)
LN2_LO,LN2_HI=ln_1_to_2(F(2))
LOG5_HI=log2(F(5))[1]
D=10**24

def ceilint(x): return -((-x.numerator)//x.denominator)
def floorint(x): return x.numerator//x.denominator

def sqrt_hi(x):
    if x<0: raise ValueError('negative radicand')
    n=ceilint(x*D*D); a=isqrt(n)
    return F(a if a*a==n else a+1,D)

def ln_hi(x): return mul(log2(x),(LN2_LO,LN2_HI))[1]

def h2_hi(x):
    if not 0<=x<=1: raise ValueError('entropy domain')
    if x in (0,1): return F(0)
    return min(F(1),(-x*log2(x)[0]-(1-x)*log2(1-x)[0]))

def full_cell_data(config,cert):
    _,_,_,_,_,_,_,_,w=parameters(config)
    _,_,lam,k=decode(cert)
    # weights of matched X,X cells (sum over errors, correct, no-click).
    cells=[[k+v/wj for v in row] for wj,row in zip(w,lam)]
    rest=1-sum(w)
    return min([k]+[x for row in cells for x in row]),max([k]+[x for row in cells for x in row]),rest*k*k+sum(wj*max(x*x for x in row) for wj,row in zip(w,cells))

def sp_bounds(error,anchor,ga,gb,eta):
    ax=ga*gb; az=(1-ga)*(1-gb); ratio=az/ax
    # round DOWN each coefficient, not the entropy at a single point.
    be=floor_grid(ratio*(1+log2(anchor)[0]),D)
    bo=floor_grid(ratio*(1+log2(1-anchor)[0]),D)
    lo,hi=min(F(0),be,bo),max(F(0),be,bo)
    hv=ax*eta*(be*error+bo*(1-error))
    return (lo,hi,ax*max(be*be,bo*bo),hv,hv)

def wcp_bounds(config,cert,error):
    lo,hi,m2=full_cell_data(config,cert)
    a,r,lam,k=decode(cert)
    hv=evaluate(k,lam,honest_gains(config,error,F(config['eta'])))
    return lo,hi,m2,hv[0],hv[1]

def aggregate(rows):
    # equal numbers of rounds in eight fixed sectors; Q can be the convex hull
    # of the round score sets since the second-moment bound is affine.
    lo=min(r[0] for r in rows); hi=max(r[1] for r in rows); spread=hi-lo
    return {'min':lo,'max':hi,'range':spread,
            'var':min(spread**2/4,max(r[2] for r in rows)),
            'hon_lo':sum(r[3] for r in rows)/len(rows),
            'hon_hi':sum(r[4] for r in rows)/len(rows)}

def geat_penalties(N,alpha,F_range,var):
    assert N>0 and 1<alpha<F(3,2) and F_range>=0 and var>=0
    b=(alpha-1)/(2-alpha)
    V=(LOG5_HI+sqrt_hi(2+var))**2 # d_A=2, kappa=1
    delta=1+F_range
    # min_Q f >= min_C f, and ln(2^delta+e^2) <= (delta+4)ln2
    exp_bound=F(2)**ceilint(b*delta)
    K=(2-alpha)**3/(6*(3-2*alpha)**3*LN2_LO)*exp_bound*((delta+4)*LN2_HI)**3
    return N*b*LN2_HI*V/2,N*b*b*K

def key_budget(N,h,alpha,frange,var,ec):
    p2,p3=geat_penalties(N,alpha,frange,var)
    ev=ceilint(log2(1/EP_EV)[1]); pa=alpha/(alpha-1)*log2(1/EP_PA)[1]
    raw=N*h-p2-p3-ec-ev-pa+2
    return raw,p2,p3,ev,pa

def ec_budget(N,k_prob_hi,e_mean):
    # Honest-independent Bernoulli indicators, not a bound on attacks.
    delta=sqrt_hi(N*ln_hi(1/EP_K)/2)
    kmax=min(N,ceilint(N*k_prob_hi+delta))
    emax=min(kmax,ceilint(N*k_prob_hi*e_mean+sqrt_hi(N*ln_hi(1/EP_E)/2)))
    # Random 2-universal syndrome: list of strings in Hamming ball on kept positions.
    # Hamming ball <= 2^(kmax h2(emax/kmax)) for emax/kmax <= 1/2, otherwise <= 2^kmax.
    h=F(1) if emax*2>kmax else h2_hi(F(emax,kmax)) if kmax else F(0)
    ec=ceilint(kmax*h+log2(1/EP_DEC)[1])
    return kmax,emax,ec

def main():
    data=json.loads((HERE/'phase5_certificates.json').read_text()); config=data['config']
    certs={c['name']:c for c in data['certificates']}
    for c in certs.values(): verify(config,c)
    mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config); eta=F(config['eta'])
    errors=[F(certs[f'cap2_sector_{m}']['honest_error']) for m in range(8)]
    avg=sum(errors)/8
    sp={'pooled':aggregate([sp_bounds(e,avg,ga,gb,eta) for e in errors]),
        'sector':aggregate([sp_bounds(e,e,ga,gb,eta) for e in errors])}
    wcp={}
    for cap in config['lambda_bounds']:
        wcp[f'cap{cap}_pooled']=aggregate([wcp_bounds(config,certs[f'cap{cap}_pooled'],e) for e in errors])
        wcp[f'cap{cap}_sector']=aggregate([wcp_bounds(config,certs[f'cap{cap}_sector_{m}'],e) for m,e in enumerate(errors)])
    grid=sorted({F(1)+F(i,10**k) for k in range(1,13) for i in (1,2,5) if F(i,10**k)<F(1,2)}|{F(13,10),F(14,10)})
    rows=[]; exact=[]
    for name,funcs,kprob in [('SP',sp,aZ*eta),('WCP',wcp,ps[sig]*aZ*(1-expneg(mus[sig]*eta)[0]))]:
        for N in [10**8,10**10,10**12,10**14]:
            assert N%8==0
            kmax,emax,ec=ec_budget(N,kprob,avg)
            # A single common pre-declared score acceptance event for all candidates
            # in each source model at this N; union bound honest abort <= EP_AT.
            for method,a in funcs.items():
                margin=ceil_grid(a['range']*sqrt_hi(ln_hi(F(len(funcs))/EP_AT)/(2*N)),D)
                h=floor_grid(a['hon_lo']-margin,D)
                scored=[(key_budget(N,h,alpha,a['range'],a['var'],ec),alpha) for alpha in grid]
                (raw,p2,p3,ev,pa),alpha=max(scored,key=lambda z:z[0][0]); ell=max(0,floorint(raw))
                eps_com=EP_AT+EP_K+EP_E+EP_DEC if ell>0 else F(1)
                r={'source':name,'N':N,'method':method,'honest_f_lower':dec(a['hon_lo'],15),'acceptance_h_lower':dec(h,15),'score_range_upper':dec(a['range'],9,True),'variance_upper':dec(a['var'],9,True),'alpha':str(float(alpha)),'key_entropy_acceptance_lower_bits':floorint(N*h),'GEAT_second_order_upper_bits':ceilint(p2),'GEAT_third_order_upper_bits':ceilint(p3),'EC_bits':ec,'EV_bits':ev,'PA_penalty_upper_bits':ceilint(pa),'raw_key_length_bound_floor':floorint(raw),'secure_key_bits':ell,'secure_rate_lower_bits_per_emitted_round':dec(F(ell,N),15),'eps_reference':str(EP_PA+EP_EV),'honest_abort_upper':str(eps_com),'max_kept':kmax,'max_errors':emax,'status':'POSITIVE_REFERENCE_BOUND' if ell>0 else 'ABORT_NO_POSITIVE_CERTIFIED_LENGTH'}
                rows.append(r)
                exact.append({'source':name,'N':N,'method':method,**{k:str(v) for k,v in a.items()},'h':str(h),'margin':str(margin),'alpha':str(alpha),'second_order_upper':str(p2),'third_order_upper':str(p3),'ec':ec,'ev':ev,'pa_upper':str(pa),'raw_lower':str(raw),'ell':ell,'honest_abort_upper':str(eps_com),'kmax':kmax,'emax':emax})
                # Monotonic safety sanity checks.
                assert h<=a['hon_lo'] and p2>=0 and p3>=0 and ell<=N
                assert raw<=N*a['hon_lo'] and (ell==0 or F(ell)<=raw)
    with (HERE/'finite_key_results.csv').open('w',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    record={'source':'Kamin arXiv:2406.10198v3 Eqs.(10),(11),(16), conservative global upper bounds; Phase 5 exact certificate verifier','phase5_sha256':hashlib.sha256((HERE/'phase5_certificates.json').read_bytes()).hexdigest(),'config':config,'alpha_grid':[str(x) for x in grid],'eps_PA':str(EP_PA),'eps_EV':str(EP_EV),'eps_AT_com':str(EP_AT),'eps_keep_com':str(EP_K),'eps_error_com':str(EP_E),'eps_decode_com':str(EP_DEC),'reference_only':True,'rows':exact}
    (HERE/'finite_key_exact.json').write_text(json.dumps(record,indent=2)+'\n')
    # Independent boundary and negative checks for arithmetic and key budget.
    for x in [F(0),F(1,10**40),F(2),F(99,7),F(10**30)]:
        u=sqrt_hi(x); assert u*u>=x and (u==0 or (u-F(1,D))**2<x or u==F(1,D))
    for x in [F(0),F(1,2),F(1)]: assert h2_hi(x)>=(1 if x==F(1,2) else 0)
    assert key_budget(10**8,F(0),F(10001,10000),F(160),F(6400),1000)[0]<0
    print('Phase 5 independent exact verification: PASS',len(certs),'certificates')
    print('Exact rational finite-key records:',len(rows),'rows; alpha candidates:',len(grid))
    print('Model:',config['model'],'eight equal fixed sectors, ideal authenticated channel')
    print('Reference epsilon =',str(EP_PA+EP_EV),'honest abort upper for positive lengths =',str(EP_AT+EP_K+EP_E+EP_DEC))
    for r in rows:
        print(r['source'],r['N'],r['method'],'h',r['acceptance_h_lower'],'EC',r['EC_bits'],'alpha',r['alpha'],'ell',r['secure_key_bits'],'R',r['secure_rate_lower_bits_per_emitted_round'],r['status'])
    print('Boundary checks: PASS. No original Fig. 2 reproduction or physical source certification.')
if __name__=='__main__': main()
