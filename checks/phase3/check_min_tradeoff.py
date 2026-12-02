"""Regression tests for the analytic SP min-tradeoff in Phase 3.
Not a numerical security certificate. Requires only NumPy.
"""
import numpy as np
from itertools import product
rng=np.random.default_rng(20261126)
TOL=1e-10

def ket(b,basis):
    return np.array([1,(-1)**b*(1 if basis=='Z' else 1j)])/np.sqrt(2)

def h2(e):
    e=float(np.clip(e,0,1))
    return 0. if e in (0.,1.) else -e*np.log2(e)-(1-e)*np.log2(1-e)

def entropy(rho):
    w=np.linalg.eigvalsh((rho+rho.conj().T)/2)
    assert w.min()>=-TOL
    w=w[w>1e-15]
    return -np.sum(w*np.log2(w))

def cq_entropy(blocks):
    # blocks have total trace 1. H(S|EF)=sum S(block)-S(sum blocks).
    return sum(entropy(a) for a in blocks)-entropy(sum(blocks))

def isometry():
    z=rng.normal(size=(6,4))+1j*rng.normal(size=(6,4))
    return np.linalg.qr(z)[0]

def memory():
    z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    r=z@z.conj().T
    return r/np.trace(r)

def effect_output(V,rho,b,basis,bb,y,theta):
    # V: Q(2) E(2) -> B(3) E'(2); rho on E,F (2,2).
    # Explicit PSB encoding and compensation, not assumed cancelled.
    u=np.diag([1,np.exp(1j*theta)])
    comp=np.diag([1,np.exp(-1j*theta),1])
    v=comp@np.eye(3)
    W=np.kron(np.kron(v,np.eye(2))@V,np.eye(2))
    s=u@ket(b,basis)
    out=W@np.kron(np.outer(s,s.conj()),rho)@W.conj().T
    p=np.array([0,0,1]) if y==2 else np.r_[ket(y,bb),0]
    left=np.kron(p.conj()[None,:],np.eye(4))
    return left@out@left.conj().T

def branch(V,rho,theta,ga,gb,keep):
    qerr=qok=total=0.; H=0.; gen=[np.zeros((4,4),complex) for _ in range(2)]
    for b,ba,bb,y in product(range(2),('Z','X'),('Z','X'),range(3)):
        p=(ga if ba=='X' else 1-ga)*(gb if bb=='X' else 1-gb)/2
        block=p*effect_output(V,rho,b,ba,bb,y,theta)
        z=float(np.trace(block).real); total+=z
        if ba==bb=='X' and y<2:
            if b==y:qok+=z
            else:qerr+=z
        if keep and ba==bb=='Z' and y<2:gen[b]+=block
    dgen=float(np.trace(sum(gen)).real)
    if dgen>1e-14:H=dgen*cq_entropy([b/dgen for b in gen])
    return qerr,qok,H,dgen,total

def score(a,b,ga,gb,t,keep):
    k=(1-ga)*(1-gb)/(ga*gb)*keep
    return k*((1+np.log2(t))*a+(1+np.log2(1-t))*b)

def perspective(a,b,ga,gb,keep):
    return (1-ga)*(1-gb)/(ga*gb)*keep*(a+b)*(1-h2(a/(a+b))) if a+b>1e-15 else 0.

max_norm=max_detect=max_tangent_violation=max_entropy_violation=0.; n=0
# Arbitrary history-dependent attack, with incoming E-F correlations.
for m in range(8):
    for ga,gb in [(0.2,0.3),(0.05,0.05),(0.5,0.5)]:
        for _ in range(24):
            # Two classical history values; conditional E-F states and attacks differ.
            w=rng.dirichlet([1,1]); keep=int(rng.integers(0,2));
            branches=[branch(isometry(),memory(),2*np.pi*m/8,ga,gb,keep) for _ in range(2)]
            a,b,H,dgen,total=w@np.array(branches)
            L=perspective(a,b,ga,gb,keep)
            max_norm=max(max_norm,abs(total-1))
            max_detect=max(max_detect,abs(dgen-keep*(1-ga)*(1-gb)/(ga*gb)*(a+b)))
            max_entropy_violation=max(max_entropy_violation,L-H)
            for t in [0.001,0.01,0.08,0.5,0.92,0.999]:
                v=score(a,b,ga,gb,t,keep)
                max_tangent_violation=max(max_tangent_violation,v-L)
                assert v<=H+TOL
                n+=1
assert max(max_norm,max_detect,max_tangent_violation,max_entropy_violation)<=TOL
# Deterministic simplex boundary check (including no detection, e=0,1,1/2).
grid_max=0.; count=0
for d in np.linspace(0,1,51):
    for e in np.linspace(0,1,101):
        a=.06*d*e;b=.06*d*(1-e)
        for t in [.001,.01,.05,.5,.95,.999]:
            grid_max=max(grid_max,score(a,b,.2,.3,t,1)-perspective(a,b,.2,.3,1));count+=1
assert grid_max<=TOL
# Identity/no-loss in both encoded frames and complete erasure (CPTP via larger environment).
# Instead of a nonisometric map, verify analytic limits directly.
assert abs(perspective(0,.06,.2,.3,1)-.56)<TOL
assert perspective(0,0,.2,.3,1)==0
assert abs(perspective(.03,.03,.2,.3,1))<TOL
assert perspective(.01,.05,.2,.3,0)==0
print('Phase 3: ideal single-photon reference; NumPy',np.__version__)
print('seed=20261126; tolerance=',TOL)
print('random history mixtures=',8*3*24,'; tested affine inequalities=',n)
print(f'normalization residual={max_norm:.3e}')
print(f'key/test detection scaling residual={max_detect:.3e}')
print(f'max positive violation of perspective <= actual cq entropy={max_entropy_violation:.3e}')
print(f'max positive violation of tangent <= perspective={max_tangent_violation:.3e}')
print(f'boundary-grid inequalities={count}; max positive violation={grid_max:.3e}')
print('zero detection, zero error, half error, discarded sector: PASS')
print('PASS (consistency tests only; analytic proof is the security argument).')
# First-order illustrative comparison, equal detected weights; NOT finite key.
for e in [.01,.09,.05]: print(f'e={e:.2f}, entropy_per_detected_key_event={1-h2(e):.12f}')
print(f'Jensen gap, equal weights e=0.01,0.09: {(1-h2(.01)+1-h2(.09))/2-(1-h2(.05)):.12f}')
