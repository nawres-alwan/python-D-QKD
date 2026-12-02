"""Phase 4: finite outer model and regression tests (not solver certificates).
Run: python check_decoy_model.py
Requires NumPy/SciPy. Uses exact mathematical model with floating-point checks.
The LP diagnostic deliberately drops the Choi PSD constraints; it is a further
outer relaxation. It is NOT a certified optimizer or reproduction of Fig. 2.
"""
import math
from itertools import product
import numpy as np
import scipy
from scipy.stats import poisson
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack

MU=np.array([.6,.1,.001]); PMU=np.array([.8,.1,.1]) # illustrative, not manuscript optimization
GA=GB=.5; AZ=(1-GA)*(1-GB); AX=GA*GB
X=list(product(range(2),range(2))) # (basis 0=Z, 1=X, bit)
K=10; TOL=2e-9; rng=np.random.default_rng(20261126)

def ket(n,x,theta=0.):
    basis,bit=x; a=np.pi*bit+np.pi/2*basis+theta
    return np.array([np.sqrt(math.comb(n,j)/2**n)*np.exp(1j*j*a) for j in range(n+1)])

def projector(basis,y):
    v=np.r_[ket(1,(basis,y)),0.] if y<2 else np.array([0.,0.,1.])
    return np.outer(v,v.conj())
P=np.array([[projector(b,y) for y in range(3)] for b in range(2)])
PD=P[0,0]+P[0,1]

def entropy(r):
    w=np.linalg.eigvalsh((r+r.conj().T)/2); assert min(w)>=-TOL
    w=w[w>1e-14]; return -np.dot(w,np.log2(w))

def h2(e):
    e=float(np.clip(e,0,1)); return -e*np.log2(e)-(1-e)*np.log2(1-e) if 0<e<1 else 0.

def phi(u,v):
    return (u+v)*(1-h2(u/(u+v))) if u+v>0 else 0.

def trE(a,d):
    # tensor order input reference, B, environment (environment arbitrary).
    k=a.shape[0]//(d*3)
    return np.trace(a.reshape(d,3,k,d,3,k),axis1=2,axis2=5).reshape(d*3,d*3)

def random_choi(n,theta):
    # Attack Q_n E -> B E', with arbitrary mixed incoming memory (dimension 2).
    # The input memory may be purified by an external reference; tracing that
    # reference does not change this reduced CP map. Two histories are mixed below.
    d=n+1; k=max(2,math.ceil(2*d/3)+1)
    z=rng.normal(size=(3*k,2*d))+1j*rng.normal(size=(3*k,2*d))
    V=np.linalg.qr(z)[0]; U=np.diag(np.exp(1j*theta*np.arange(d)))
    C=np.diag([1,np.exp(-1j*theta),1])
    V=np.kron(C,np.eye(k))@V@np.kron(U,np.eye(2))
    z=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); rho=z@z.conj().T;rho/=np.trace(rho)
    blocks=np.zeros((d*3,d*3),complex)
    for i,j in product(range(d),repeat=2):
        a=np.zeros((d,d));a[i,j]=1
        out=V@np.kron(a,rho)@V.conj().T
        blocks[i*3:(i+1)*3,j*3:(j+1)*3]=trE(out,1)
    return blocks

def yields(J,n):
    d=n+1; out=np.zeros((4,2,3))
    for x in range(4):
        a=ket(n,X[x]); rho=np.outer(a,a.conj())
        for b,y in product(range(2),range(3)):
            out[x,b,y]=np.trace(J@np.kron(rho.T,P[b,y])).real
    return out

def jcheck(J,n):
    d=n+1
    return max(np.linalg.norm(J-J.conj().T,ord=np.inf),max(0.,-np.linalg.eigvalsh((J+J.conj().T)/2).min()),np.max(np.abs(np.trace(J.reshape(d,3,d,3),axis1=1,axis2=3)-np.eye(d))))

def gain(Y,T):
    weights=poisson.pmf(np.arange(Y.shape[0])[None,:],MU[:,None])
    return np.einsum('un,nxby->uxby',weights,Y)+T

def score(Q):
    # Full test probability: p_mu * gamma_A/2 * p_B(basis) * Q.
    # Generation score has intensity and bot; independent of detection.
    test=PMU[:,None,None,None]*GA/2*np.array([1-GB,GB])[None,None,:,None]*Q[:,2:,:,:]
    gen=PMU*(1-GA)
    return np.r_[test.ravel(),gen]

def structural_residual(Y,T,Q):
    tail=poisson.sf(Y.shape[0]-1,MU)
    return max(np.max(np.abs(Y.sum(-1)-1)),max(0.,-Y.min()),np.max(np.abs(Y[:,:,0,2]-Y[:,:,1,2])),np.max(np.abs(Y[0]-Y[0,0:1])),np.max(np.abs(T.sum(-1)-tail[:,None,None])),max(0.,-T.min()),np.max(np.abs(T[:,:,0,2]-T[:,:,1,2])),np.max(np.abs(Q.sum(-1)-1)),abs(score(Q).sum()-1),max(0.,-Q.min()))

def W(J):
    tau=np.kron(np.eye(2),PD)@(J/2)@np.kron(np.eye(2),PD)
    D=np.zeros_like(tau)
    for bit in range(2):
        a=ket(1,(0,bit)).conj(); L=np.kron(np.outer(a,a.conj()),np.eye(3))
        D+=L@tau@L
    # homogeneous relative entropy to pinched state, including zero trace.
    return entropy(D)-entropy(tau)

def uv(Y1):
    return (Y1[2,1,1]+Y1[3,1,0])/2, (Y1[2,1,0]+Y1[3,1,1])/2

def lp_model(K,Q):
    """Full normalized yield/tail outer LP. Drops the Choi link on purpose.
    Q uses only X preparation rows for constraints, as in the protocol score.
    Returns structural and gain rows, rhs and indices. Tail variables are normalized by tail mass. No empirical IID step.
    """
    nY=(K+1)*24; nv=nY+len(MU)*24
    def iy(n,x,b,y):return ((n*4+x)*2+b)*3+y
    def it(j,x,b,y):return nY+((j*4+x)*2+b)*3+y
    rows=[]; rhs=[]
    def add(pairs,val):
        r=np.zeros(nv)
        for idx,v in pairs:r[idx]+=v
        rows.append(r);rhs.append(val)
    for n,x,b in product(range(K+1),range(4),range(2)):
        add([(iy(n,x,b,y),1) for y in range(3)],1.)
    for n,x in product(range(K+1),range(4)):
        add([(iy(n,x,0,2),1),(iy(n,x,1,2),-1)],0.)
    for x,b,y in product(range(1,4),range(2),range(3)):
        add([(iy(0,x,b,y),1),(iy(0,0,b,y),-1)],0.)
    for j,x,b in product(range(len(MU)),range(4),range(2)):
        add([(it(j,x,b,y),1) for y in range(3)],1.)
    for j,x in product(range(len(MU)),range(4)):
        add([(it(j,x,0,2),1),(it(j,x,1,2),-1)],0.)
    nstruct=len(rows)
    for j,x,b,y in product(range(len(MU)),range(2,4),range(2),range(3)):
        add([(iy(n,x,b,y),poisson.pmf(n,MU[j])) for n in range(K+1)]+[(it(j,x,b,y),poisson.sf(K,MU[j]))],Q[j,x,b,y])
    return csr_matrix(np.array(rows)),np.array(rhs),iy,it,nv,nstruct

def solve_lp(K,Y,T,Q,anchor):
    A,b,iy,it,nv,nstruct=lp_model(K,Q)
    vec=np.r_[Y.ravel(),(T/poisson.sf(K,MU)[:,None,None,None]).ravel()]
    assert np.max(np.abs(A@vec-b))<=TOL and min(vec)>=-TOL
    u=np.zeros(nv); v=u.copy()
    for x in [2,3]:
        bit=X[x][1]; u[iy(1,x,1,1-bit)]=.5;v[iy(1,x,1,bit)]=.5
    def solve(c):
        # Explicit numerical diagnostic interval, NOT a finite-key confidence interval.
        G=A[nstruct:]; gb=b[nstruct:]; width=1e-8
        res=linprog(c,A_eq=A[:nstruct],b_eq=b[:nstruct],A_ub=vstack([G,-G]),b_ub=np.r_[gb+width,-gb+width],bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        assert res.success,res.message
        assert np.max(np.abs(A[:nstruct]@res.x-b[:nstruct]))<=1e-7, np.max(np.abs(A[:nstruct]@res.x-b[:nstruct]))
        assert np.max(np.abs(G@res.x-gb))<=width+1e-7
        return float(res.fun)
    dlow=solve(u+v); uup=-solve(-u)
    lin=(1+np.log2(anchor))*u+(1+np.log2(1-anchor))*v
    L=PMU[0]*poisson.pmf(1,MU[0])*AZ*solve(lin)
    true_u,true_v=uv(Y[1]); true_d=true_u+true_v
    assert dlow<=true_d+TOL and uup>=true_u-TOL
    assert L<=PMU[0]*poisson.pmf(1,MU[0])*AZ*phi(true_u,true_v)+TOL
    eup=min(1,max(0,uup)/dlow) if dlow>0 else 1.
    assert true_d==0 or eup+1e-7>=true_u/true_d
    return true_d,true_u/true_d if true_d>0 else np.nan,dlow,uup,eup,L

def honest_yields(n,eta,err):
    # explicit illustration: pure loss plus basis-independent bit flip;
    # above cutoff exact tails also obey physical constraints.
    out=np.zeros((4,2,3));d=1-(1-eta)**n
    for x,b in product(range(4),range(2)):
        basis,bit=X[x];out[x,b,2]=1-d
        if basis==b:out[x,b,bit]=d*(1-err);out[x,b,1-bit]=d*err
        else:out[x,b,:2]=d/2
    return out

max_fock=max_choi=max_struct=max_link=max_W_violation=max_phase3_violation=0.
for m,n,x in product(range(8),range(K+1),range(4)):
    theta=2*np.pi*m/8; a=ket(n,X[x],theta);b=ket(n,X[x]);
    max_fock=max(max_fock,abs(np.vdot(a,a)-1),np.max(np.abs(a-np.exp(1j*theta*np.arange(n+1))*b)))
# Verify global phase randomization, truncated optical coherent vectors.
for mu,m,x in product(MU,range(8),range(4)):
    blocks=[np.sqrt(poisson.pmf(n,mu))*ket(n,X[x],2*np.pi*m/8) for n in range(6)]
    state=np.concatenate(blocks); labels=np.repeat(np.arange(6),np.arange(1,7));
    avg=np.zeros((len(state),len(state)),complex)
    for phase in np.arange(16)*2*np.pi/16:
        a=state*np.exp(1j*phase*labels);avg+=np.outer(a,a.conj())/16
    exact=np.outer(state,state.conj())*(labels[:,None]==labels[None,:]);max_fock=max(max_fock,np.max(np.abs(avg-exact)))
# Random correlated-memory attacks, mixed over two public histories, each n
# has a CPTP map; tail beyond K+2 is complete erasure.
count=0;lp_count=0
for m in range(8):
    for rep in range(3):
        theta=2*np.pi*m/8; allY=[]; w=rng.dirichlet([1,1]);
        for n in range(K+3):
            J=w[0]*random_choi(n,theta)+w[1]*random_choi(n,theta)
            max_choi=max(max_choi,jcheck(J,n)); yn=yields(J,n);allY.append(yn)
            if n==1:
                u,v=uv(yn);max_W_violation=max(max_W_violation,phi(u,v)-W(J));
                # first-order coefficient of Phase 3 for all emitted WCP rounds
                for a in [.005,.03,.1,.5,.95]:
                    lin=(1+np.log2(a))*u+(1+np.log2(1-a))*v
                    max_phase3_violation=max(max_phase3_violation,lin-phi(u,v))
                J1=J.copy()
        allY=np.array(allY);Y=allY[:K+1];
        T=np.einsum('un,nxby->uxby',poisson.pmf(np.arange(K+1,K+3)[None,:],MU[:,None]),allY[K+1:]);
        T[:,:,:,2]+=poisson.sf(K+2,MU)[:,None,None]
        Q=gain(Y,T);max_struct=max(max_struct,structural_residual(Y,T,Q));max_link=max(max_link,np.max(np.abs(Y[1]-yields(J1,1))));count+=1
        # independent LP check of physical point and optimization coverage
        solve_lp(K,Y,T,Q,.05);lp_count+=1
# Honest example at 50 km, 0.2 dB/km, eta_det .85, no dark counts (explicitly simplified)
print('Phase 4: optical/decoy feasible-model consistency, not numerical security certification')
print('NumPy',np.__version__,'SciPy',scipy.__version__,'seed=20261126')
print('Illustrative parameters: mu=',MU,'p_mu=',PMU,'gamma_A=gamma_B=0.5; cutoff=',K)
print('Poisson tails:',', '.join(f'{mu:g}: {poisson.sf(K,mu):.12e}' for mu in MU))
print('Fock/phase-randomization checks=',8*(K+1)*4+len(MU)*8*4,'max residual=',f'{max_fock:.3e}')
print('Random two-history mixtures=',count,'CPTP/Choi checks=',count*(K+3),'max residual=',f'{max_choi:.3e}')
print('Structural constraints and score normalization max residual=',f'{max_struct:.3e}')
print('Single-photon Choi link residual=',f'{max_link:.3e}')
print('Max positive violation of uncertainty lower bound <= W:',f'{max(0,max_W_violation):.3e}')
print('Max positive violation of Phase 3 tangent <= perspective:',f'{max(0,max_phase3_violation):.3e}')
assert max(max_fock,max_choi,max_struct,max_link,max_W_violation,max_phase3_violation)<TOL
print('Illustrative loss model: eta=.085, dark counts=0; LP relaxation diagnostics ONLY (gain interval half-width 1e-8)')
print('m   e_true    d1_true       d1_LP_low     errYield_LP_up   phaseErr_LP_up  tangent_LP_value')
for m,e in enumerate([.005,.01,.015,.022,.032,.045,.06,.08]):
    eta=.85*10**(-10/10);Y=np.array([honest_yields(n,eta,e) for n in range(K+1)])
    # Physical exact total mixture: Q_no=exp(-mu eta) in pure-loss channel;
    # tail is actual aggregate difference. Use nonnegative stable summation,
    # then account remaining beyond n=40 as erasure (negligible but explicit).
    tailY=np.array([honest_yields(n,eta,e) for n in range(K+1,41)])
    T=np.einsum('un,nxby->uxby',poisson.pmf(np.arange(K+1,41)[None,:],MU[:,None]),tailY)
    T[:,:,:,2]+=poisson.sf(40,MU)[:,None,None]
    Q=gain(Y,T);assert structural_residual(Y,T,Q)<TOL
    d,etrue,dlow,uup,eup,L=solve_lp(K,Y,T,Q,e);lp_count+=1
    print(f'{m:1d}   {etrue:.5f}   {d:.9f}   {dlow:.9f}   {uup:.9f}      {eup:.9f}      {L:.9f}')
# Explicit invalid witness: independently bounded tails need not sum to true mass.
wrong=np.ones((len(MU),4,2,3))*poisson.sf(K,MU)[:,None,None,None]
assert np.any(np.abs(wrong.sum(-1)-poisson.sf(K,MU)[:,None,None])>0)
# Complete erasure and vacuum cases, positive and zero mean.
assert abs(phi(0,0))==0 and poisson.sf(K,0)==0
print('LP physical-witness/coverage checks=',lp_count,'PASS (floating-point diagnostics)')
print('Negative control (independent tail bounds without normalization): detected')
print('PASS. No SDP optimized bound, rigorous dual certificate, finite-key or physical-device certification claimed.')
