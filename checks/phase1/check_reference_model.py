"""Phase 1: structural/numerical checks, NOT an entropy or security certificate.
Run: python check_reference_model.py (requires numpy).
All random channels/states are test fixtures, not experimental or performance data.
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261126)
tol = 1e-12
I2, I3 = np.eye(2), np.eye(3)
P = lambda v: np.outer(v, v.conj())

def maxabs(a):
    return float(np.max(np.abs(a)))

def unitary(theta):
    return np.diag([1, np.exp(1j*theta)])

def state(b, basis):
    return np.array([1, (-1)**b*(1 if basis==0 else 1j)])/np.sqrt(2)

def partial_trace(rho, dims, traced):
    x = rho.reshape(*dims, *dims)
    dims = list(dims)
    for j in sorted(traced, reverse=True):
        x = np.trace(x, axis1=j, axis2=j+len(dims))
        dims.pop(j)
    d = int(np.prod(dims))
    return x.reshape(d,d)

def random_isometry(dout, din):
    z = rng.normal(size=(dout,din))+1j*rng.normal(size=(dout,din))
    return np.linalg.qr(z, mode='reduced')[0]

def random_density(d):
    v = rng.normal(size=d)+1j*rng.normal(size=d)
    return P(v/np.linalg.norm(v))

# Bob output order: early, late, vacuum/no-detection.
Pi = {(a,b): np.pad(P(state(b,a)), ((0,1),(0,1)))
      for a,b in itertools.product(range(2), repeat=2)}
for a in range(2): Pi[a,2] = np.diag([0,0,1])
errors = dict.fromkeys(['unitarity','orthogonality','MUB','sector_cancellation',
    'source_marginal','average_signal','povm_sum','corrected_basis_sign',
    'born_formula','channel_trace_preserving','joint_channel_equivalence',
    'output_marginal','probability_normalization','choi_trace_preserving'],0.)

def check(name, value): errors[name] = max(errors[name], float(value))

M=8; gamma_a=0.13; gamma_b=0.21
xs=list(itertools.product(range(2),range(2))) # (bit,basis)
p=np.array([(1-gamma_a if a==0 else gamma_a)/2 for b,a in xs])
phis=np.stack([state(b,a) for b,a in xs])
xi0=(np.sqrt(p)[:,None]*phis).reshape(-1)
rho_a0=partial_trace(P(xi0),[4,2],[1])
# Eve's input memory E is entangled with an external reference F.
rho_ef=random_density(4)
rho_e=partial_trace(rho_ef,[2,2],[1])
# V: Q(2) E(2) -> B(3) E'(2) discarded environment(2).
V=random_isometry(12,4)
K=V.reshape(6,2,4).transpose(1,0,2)
check('channel_trace_preserving',maxabs(sum(k.conj().T@k for k in K)-np.eye(4)))
# One representative induced channel Q -> B at a fixed input Eve memory.
def induced(a):
    return partial_trace(sum(k@np.kron(a,rho_e)@k.conj().T for k in K),[3,2],[1])
J=np.block([[induced(np.outer(I2[:,i],I2[:,j])) for j in range(2)] for i in range(2)])
check('choi_trace_preserving',maxabs(partial_trace(J,[2,3],[1])-I2))
assert np.linalg.eigvalsh((J+J.conj().T)/2).min()>=-tol

for m in range(M):
    theta=2*np.pi*m/M
    U=unitary(-theta); Up=U.conj().T
    comp=np.diag([1,np.exp(-1j*theta),1])
    check('unitarity',maxabs(U@Up-I2))
    p_m=np.stack([Up@phi for phi in phis])
    xi=(np.sqrt(p)[:,None]*p_m).reshape(-1)
    check('source_marginal',maxabs(partial_trace(P(xi),[4,2],[1])-rho_a0))
    for a in range(2):
        psi=[Up@state(b,a) for b in range(2)]
        check('orthogonality',abs(np.vdot(*psi)))
        check('average_signal',maxabs(sum(P(v) for v in psi)/2-I2/2))
        check('povm_sum',maxabs(sum(Pi[a,y] for y in range(3))-I3))
        for b in range(2):
            v=Up@state(b,a)
            check('sector_cancellation',maxabs(U@v-state(b,a)))
            for b2 in range(2):
                check('MUB',abs(abs(np.vdot(v,Up@state(b2,1-a)))**2-.5))
            # Active basis selector uses negative sign.
            z=unitary(-a*np.pi/2)@U@v
            check('corrected_basis_sign',abs(abs(np.vdot(state(b,0),z))**2-1))
            for delta in [0.,.1,np.pi/2,-np.pi/2,np.pi]:
                z=unitary(-a*np.pi/2)@unitary(-(theta-delta))@v
                for y in range(2):
                    expected=(1+(-1)**(y+b)*np.cos(delta))/2
                    check('born_formula',abs(abs(np.vdot(state(y,0),z))**2-expected))
    # Joint state identity with source-replacement register A and external reference F.
    # input ordering A Q E F, output A B E' F
    inp=np.kron(P(xi),rho_ef)
    inp0=np.kron(P(xi0),rho_ef)
    left_ops=[np.kron(np.kron(np.eye(4),np.kron(comp,I2)@k),I2) for k in K]
    right_ops=[np.kron(np.kron(np.eye(4),np.kron(comp,I2)@k@np.kron(Up,I2)),I2) for k in K]
    out=sum(k@inp@k.conj().T for k in left_ops)
    out0=sum(k@inp0@k.conj().T for k in right_ops)
    check('joint_channel_equivalence',maxabs(out-out0))
    check('output_marginal',maxabs(partial_trace(out,[4,3,2,2],[1,2,3])-rho_a0))
    # All b, basis, Bob basis and y including losses, on same arbitrary attack.
    probs=[]
    for x,(b,a) in enumerate(xs):
        r=comp@induced(P(p_m[x]))@comp.conj().T
        for ap in range(2):
            for y in range(3):
                pr=p[x]*(gamma_b if ap else 1-gamma_b)*np.trace(Pi[ap,y]@r).real
                assert pr>=-tol
                probs.append(pr)
    check('probability_normalization',abs(sum(probs)-1))

# Exhaustive public transcript and score map, including rejected sectors.
# r is fixed independently of actual protocol data.
rows=0
for m,r,b,a,ap,y in itertools.product(range(M),range(2),range(2),range(2),range(2),range(3)):
    d=int(y!=2); t=(b,ap,y) if a==1 else None
    public=(m,a,ap,d,t)
    score=(m,t)
    kept=bool(r and a==0 and ap==0 and d)
    s=b if kept else 0; s_hat=y if kept else 0
    assert (public[0],public[4])==score
    assert (a!=0 or public[4] is None) and (kept or (s==s_hat==0))
    if kept:
        assert public==(m,0,0,1,None)
    rows+=1

print('Scope: algebraic/numerical consistency only; no security certificate.')
for name,value in errors.items():
    print(f'{name:32s} {value:.3e}  {"PASS" if value<tol else "FAIL"}')
    assert value<tol, name
print(f'transcript_and_sifting_cases     {rows} PASS')
# Demonstrate the actual sign discrepancy in manuscript Eq. (19).
wrong=unitary(np.pi/2)@state(0,1)
print('X-basis bit-0 error with positive active phase:',abs(np.vdot(state(1,0),wrong))**2)
print('All structural checks passed.')
