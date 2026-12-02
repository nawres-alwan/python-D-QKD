"""Exact, solver-independent verifier for Phase 5 affine decoy certificates.
Only Python standard library. Fractions are exact. No floating-point
operation is used for acceptance or for computing certified endpoints.
Usage: python verify_certificates.py [certificates.json]
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, sys
from functools import lru_cache

D=10**40

def floor_grid(x, d=D):
    return F(x.numerator*d//x.denominator,d)
def ceil_grid(x,d=D): return -floor_grid(-x,d)
def point(x): return F(x), F(x)
def add(x,y): return x[0]+y[0],x[1]+y[1]
def neg(x): return -x[1],-x[0]
def sub(x,y): return add(x,neg(y))
def mul(x,y):
    vals=[a*b for a in x for b in y]; return min(vals),max(vals)
def scale(x,y): return mul(x,point(y))
def isum(xs):
    lo=hi=F(0)
    for a,b in xs: lo+=a; hi+=b
    return lo,hi
def div(x,y):
    if not y[0]>0: raise ValueError('nonpositive denominator')
    return mul(x,(1/y[1],1/y[0]))
def outward(x): return floor_grid(x[0]),ceil_grid(x[1])

@lru_cache(None)
def expneg(x):
    """Alternating Taylor enclosures for rational 0 <= x <= 1."""
    if not 0<=x<=1: raise ValueError('expneg domain')
    t=s=F(1)
    for k in range(1,61): t=-t*x/k; s+=t
    return outward((s-t*x/61,s)) # 61-term odd lower, 60-term even upper

@lru_cache(None)
def ln_1_to_2(x):
    if not 1<=x<=2: raise ValueError('ln reduced domain')
    z=(x-1)/(x+1); z2=z*z; p=z; s=F(0); L=60
    for j in range(L):
        s+=2*p/(2*j+1); p*=z2
    rem=2*p/((2*L+1)*(1-z2))
    return outward((s,s+rem))

@lru_cache(None)
def log2(x):
    if x<=0: raise ValueError('log domain')
    k=0; y=x
    while y<1: y*=2; k-=1
    while y>2: y/=2; k+=1
    return outward(add(point(k),div(ln_1_to_2(y),ln_1_to_2(F(2)))))

@lru_cache(None)
def poisson(mu,K):
    if not 0<=mu<=1 or K<1: raise ValueError('Poisson domain/cutoff')
    probs=[outward(scale(expneg(mu),mu**n/factorial(n))) for n in range(K+1)]
    tail=sub(point(1),isum(probs)); tail=(max(F(0),tail[0]),min(F(1),tail[1]))
    return probs,tail

def parameters(config):
    mus=list(map(F,config['intensities'])); ps=list(map(F,config['intensity_probs']))
    ga,gb=F(config['gamma_A']),F(config['gamma_B']); K=int(config['K']); sig=int(config['signal_index'])
    if not(len(mus)==len(ps)>=2 and all(0<=mu<=1 for mu in mus) and all(p>0 for p in ps) and sum(ps)==1 and 0<ga<1 and 0<gb<1 and K>=1 and 0<=sig<len(mus)):
        raise ValueError('invalid protocol configuration')
    pp=[poisson(mu,K) for mu in mus]; aZ=(1-ga)*(1-gb); w=[p*ga*gb for p in ps]
    return mus,ps,ga,gb,K,sig,pp,aZ,w

def cost_intervals(config,anchor,keep):
    mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config)
    if not 0<anchor<1 or keep not in (0,1): raise ValueError('invalid anchor or retention')
    factor=scale(pp[sig][0][1],keep*ps[sig]*aZ)
    return [mul(factor,add(point(1),log2(anchor))),mul(factor,add(point(1),log2(1-anchor))),point(0)]

def certificate_bound(config,anchor,keep,lam):
    """Exact interval lower bound to inf over relaxed normalized simplexes.
    lam[j][o] acts on CONDITIONAL X,X outcome gains (error, correct, no click).
    The true cost includes the signal-intensity, single-photon and Z,Z factors.
    """
    mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config)
    if len(lam)!=len(mus) or any(len(v)!=3 for v in lam): raise ValueError('lambda shape')
    cost=cost_intervals(config,anchor,keep)
    rs=[]; parts=[]
    for n in range(K+1):
        rr=[sub(cost[o] if n==1 else point(0),isum(scale(pp[j][0][n],lam[j][o]) for j in range(len(mus)))) for o in range(3)]
        rs.append(rr)
        if n==0: parts.append(min((rr[0][0]+rr[1][0])/2,rr[2][0]))
        else: parts.append(min(x[0] for x in rr))
    tails=[scale(pp[j][1],-max(lam[j]))[0] for j in range(len(mus))]
    return sum(parts+tails,F(0)),rs,parts,tails

def coefficients(config,k,lam):
    mus,ps,ga,gb,K,sig,pp,aZ,w=parameters(config)
    # Scores are (mu, bot) and (mu,b,betaB,y) for X tests;
    # aggregate matched X scores over b. All unused outcomes have coef k.
    values=[k]
    for j in range(len(mus)):
        values += [k+v/w[j] for v in lam[j]]
    return min(values),max(values)

def honest_gains(config,error,eta):
    """Illustrative exact pure-loss plus bit-flip observation model, no dark counts."""
    mus,*_=parameters(config)
    if not 0<=error<=1 or not 0<=eta<=1: raise ValueError('honest model domain')
    return [[scale(d,error),scale(d,1-error),expneg(mu*eta)] for mu in mus for d in [sub(point(1),expneg(mu*eta))]]

def evaluate(k,lam,gains):
    return add(point(k),isum(scale(g,l) for gg,ll in zip(gains,lam) for g,l in zip(gg,ll)))

def decode(c): return F(c['anchor']),int(c['keep']),[[F(v) for v in row] for row in c['lambda_conditional']],F(c['k_lower'])

def verify(config,c):
    a,r,lam,k=decode(c)
    bound,rs,parts,tails=certificate_bound(config,a,r,lam)
    if k>bound: raise ValueError('intercept is not certified by exact residual bound')
    # PSD witness S_1 = sum_o (lower a_1,o - B_1) Gamma_o.
    # Gamma_o are fixed positive operators summing to I_6/2 (proved in TeX).
    # Verify the exact scalar multipliers, with no eigenvalue tolerance.
    if any(v[0]-parts[1]<0 for v in rs[1]): raise ValueError('invalid PSD witness')
    lo,hi=coefficients(config,k,lam)
    if F(c['score_min'])!=lo or F(c['score_max'])!=hi: raise ValueError('score range mismatch')
    if F(c['variance_upper'])!=(hi-lo)**2/4: raise ValueError('variance bound mismatch')
    if 'honest_error' in c:
        h=evaluate(k,lam,honest_gains(config,F(c['honest_error']),F(config['eta'])))
        if F(c['honest_f_lower'])>h[0] or F(c['honest_f_upper'])<h[1]: raise ValueError('honest interval not enclosed')
    return bound-k

def dec(x, places=12, upper=False):
    n=10**places; v=ceil_grid(x,n) if upper else floor_grid(x,n)
    a=v*n; assert a.denominator==1; z=a.numerator; sign='-' if z<0 else ''; z=abs(z)
    return f'{sign}{z//n}.{z%n:0{places}d}'

def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('certificates.json')
    obj=json.loads(path.read_text()); config=obj['config']; names=set()
    for c in obj['certificates']:
        if c['name'] in names: raise ValueError('duplicate certificate')
        names.add(c['name']); slack=verify(config,c)
        print(c['name']+': PASS exact certificate; intercept slack >= '+dec(slack,20))
    print(f'PASS {len(names)} certificates, including nonnegative Choi PSD witness weights; exact rational arithmetic; no solver required.')
if __name__=='__main__': main()
