"""Generate candidate multipliers with SciPy HiGHS; verify independently
with exact fractions. Outputs are single-round bounds, NOT finite-key rates.
"""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import linprog
import json,csv,copy,random,platform
from verify_certificates import *

OUT=Path(__file__).parent
config={'intensities':['0.6','0.1','0.001'],'intensity_probs':['0.8','0.1','0.1'],'gamma_A':'0.5','gamma_B':'0.5','signal_index':0,'K':10,'eta':'0.085','model':'Phase 4 illustrative pure loss and bit flip; no dark counts; exact independent intensity choice; X,X matched test outcomes; all retained except negative control','lambda_bounds':['2','5','10'],'anchor_selection':'fixed nominal calibration errors; not run data'}

def mid(a): return float((a[0]+a[1])/2)

def candidate(config,a,r,error,cap):
    mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config); M=len(mus)
    if not r: return [[F(0)]*3 for _ in mus],0.0
    # No-click multiplier is zero (gauge). Variables are lambda for err,ok,
    # lower residual variables k_n, and t_mu for tail min residual.
    L=2*M; size=L+(K+1)+M; C=np.zeros(size); rows=[]; rhs=[]
    gg=honest_gains(config,error,F(config['eta']))
    for j in range(M): C[2*j:2*j+2]=-np.array([mid(x) for x in gg[j][:2]])
    C[L:L+K+1]=-1
    for j in range(M): C[L+K+1+j]=-mid(pp[j][1])
    cc=cost_intervals(config,a,r)
    for n in range(K+1):
        outs=([(.5,.5),(0,0)] if n==0 else [(1,0),(0,1),(0,0)])
        for we,wc in outs:
            row=np.zeros(size); row[L+n]=1
            for j in range(M): row[2*j:2*j+2]=mid(pp[j][0][n])*np.array([we,wc])
            rows.append(row); rhs.append(we*mid(cc[0])+wc*mid(cc[1]) if n==1 else 0.)
    for j in range(M):
        for o in (0,1,2):
            row=np.zeros(size); row[L+K+1+j]=1
            if o<2: row[2*j+o]=1
            rows.append(row); rhs.append(0.)
    B=float(F(cap))
    res=linprog(C,A_ub=np.array(rows),b_ub=np.array(rhs),bounds=[(-B,B)]*L+[(None,0)]*(K+1)+[(-B,0)]*M,method='highs')
    if not res.success: raise RuntimeError(res.message)
    lam=[[F(f'{res.x[2*j]:.12f}'),F(f'{res.x[2*j+1]:.12f}'),F(0)] for j in range(M)]
    return lam,-res.fun

def create(name,error,keep=1,cap="2"):
    a=error if 0<error<1 else F(1,1000) if error==0 else F(999,1000)
    lam,obj=candidate(config,a,keep,error,cap)
    bound,rs,parts,tails=certificate_bound(config,a,keep,lam)
    k=floor_grid(bound,10**24)
    lo,hi=coefficients(config,k,lam)
    hv=evaluate(k,lam,honest_gains(config,error,F(config['eta'])))
    c={'name':name,'lambda_bound':cap,'anchor':str(a),'honest_error':str(error),'keep':keep,'lambda_conditional':[[str(x) for x in row] for row in lam],'k_lower':str(k),'score_min':str(lo),'score_max':str(hi),'variance_upper':str((hi-lo)**2/4),'honest_f_lower':str(floor_grid(hv[0],10**24)),'honest_f_upper':str(ceil_grid(hv[1],10**24)),'generator_float_objective_diagnostic':obj}
    verify(config,c)
    return c

def adversarial_checks(certs):
    rng=random.Random(5321); mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config); total=0
    for c in certs:
        a,r,lam,k=decode(c); ci=cost_intervals(config,a,r)
        for _ in range(128):
            ys=[]
            for n in range(K+1):
                e,o,d=[rng.randrange(0,1000) for _ in range(3)]
                if e+o+d==0: d=1
                if n==0: e=o=max(e,o)
                s=e+o+d; ys.append([F(e,s),F(o,s),F(d,s)])
            tails=[]
            for j in range(len(mus)):
                vals=[rng.randrange(1,1000) for _ in range(3)]; s=sum(vals); tails.append([F(v,s) for v in vals])
            gains=[[add(isum(scale(pp[j][0][n],ys[n][o]) for n in range(K+1)),scale(pp[j][1],tails[j][o])) for o in range(3)] for j in range(len(mus))]
            # Independently compare upper f to lower analytic linear cost.
            f=evaluate(k,lam,gains); cost=isum(scale(ci[o],ys[1][o]) for o in range(3))
            if f[1]>cost[0]: raise AssertionError('interval test failed')
            total+=1
    # Deliberately overstate the lower intercept, with consistent range and interval metadata.
    bad=copy.deepcopy(certs[0]); a,r,lam,k=decode(bad); bad['k_lower']=str(k+1)
    try: verify(config,bad)
    except ValueError: pass
    else: raise AssertionError('tampered certificate accepted')
    return total

def main():
    errors=[F(s) for s in ['0.005','0.01','0.015','0.022','0.032','0.045','0.06','0.08']]
    certs=[]; groups=[]
    for cap in config['lambda_bounds']:
        sec=[create(f'cap{cap}_sector_{i}',e,cap=cap) for i,e in enumerate(errors)]
        pool=create(f'cap{cap}_pooled',sum(errors)/len(errors),cap=cap)
        groups.append((cap,sec,pool)); certs.extend(sec+[pool])
    certs.append(create('discarded_sector',errors[0],0))
    checks=adversarial_checks(certs)
    obj={'schema':'phase5-decoy-affine-rational-v1','config':config,'certificates':certs,'generator':{'Python':platform.python_version(),'NumPy':np.__version__,'SciPy':scipy.__version__}}
    (OUT/'certificates.json').write_text(json.dumps(obj,indent=2)+'\n')
    cols=['name','lambda_bound','error','certified_intercept_lower','nominal_f_lower_bits_per_emitted_round','nominal_f_upper_bits_per_emitted_round','score_min','score_max','variance_upper','float_candidate_objective_diagnostic','certificate_status']
    with (OUT/'certified_bounds.csv').open('w',newline='') as fp:
        wr=csv.writer(fp); wr.writerow(cols)
        for c in certs:
            wr.writerow([c['name'],c['lambda_bound'],str(float(F(c['honest_error']))),dec(F(c['k_lower'])),dec(F(c['honest_f_lower'])),dec(F(c['honest_f_upper']),upper=True),dec(F(c['score_min'])),dec(F(c['score_max']),upper=True),dec(F(c['variance_upper']),upper=True),f"{c['generator_float_objective_diagnostic']:.12g}",'EXACT_RATIONAL_VERIFIED'])
    print('Python',platform.python_version(),'NumPy',np.__version__,'SciPy',scipy.__version__)
    print('Exact interval verification for',len(certs),'certificates.')
    print('Exact rational adversarial simplex checks:',checks,'PASS; tampered intercept rejected.')
    for cap,sec,pool in groups:
        print('Multiplier cap',cap)
        for c in sec+[pool]: print(c['name'], 'f >=',dec(F(c['honest_f_lower'])), 'certified k_lower',dec(F(c['k_lower'])), 'range',dec(F(c['score_min'])),dec(F(c['score_max']),upper=True))
        sec_lo=sum(F(c['honest_f_lower']) for c in sec)/8; sec_hi=sum(F(c['honest_f_upper']) for c in sec)/8
        gap_lo=sec_lo-F(pool['honest_f_upper']); gap_hi=sec_hi-F(pool['honest_f_lower'])
        mn=min(F(c['score_min']) for c in sec); mx=max(F(c['score_max']) for c in sec); var=(mx-mn)**2/4
        print('Sector weighted nominal f in ['+dec(sec_lo)+', '+dec(sec_hi,upper=True)+']')
        print('Pooled nominal f in ['+dec(F(pool['honest_f_lower']))+', '+dec(F(pool['honest_f_upper']),upper=True)+']')
        print('Nominal difference of chosen certified affine functions in ['+dec(gap_lo)+', '+dec(gap_hi,upper=True)+']')
        print('Common sector score range ['+dec(mn)+', '+dec(mx,upper=True)+']; variance upper '+dec(var,upper=True))
    print('Discarded sector certificate:',verify(config,certs[-1]),'exact zero (all coefficients and intercept zero).')
    print('No finite-size correction, secrecy budget, empirical acceptance infimum or key rate computed.')
if __name__=='__main__': main()
