"""Phase 7: exact checks, not device calibration. Standard library only.
Run: python check_physical_reduction.py
Phase-5 verifier and Phase-6 exact records copied into inputs/ from verified package.
"""
from fractions import Fraction as F
from pathlib import Path
import csv, hashlib, json, random, sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'inputs'))
from verify_certificates import verify, decode, parameters, evaluate, honest_gains, dec

def tv(p,q):
    assert sum(p)==sum(q)==1
    return sum(abs(a-b) for a,b in zip(p,q))/2

def mv(A,p): return [sum(a*b for a,b in zip(row,p)) for row in A]
def stochastic(n,rng):
    cols=[]
    for _ in range(n):
        c=[F(rng.randint(1,50)) for _ in range(n)]; s=sum(c); cols.append([v/s for v in c])
    return list(map(list,zip(*cols)))
def normdiff(A,B): return max(tv(a,b) for a,b in zip(zip(*A),zip(*B)))
def apply(chain,p):
    for A in chain: p=mv(A,p)
    return p

def cq_block_norm(A):
    # exact trace distance for matrices with only symmetric off-diagonal +/- 1 entries
    # used below for the Bell-state pair: nonzero block [[0,1],[1,0]].
    assert A==[[0,1],[1,0]]
    return F(1) # half trace norm: eigenvalues +1,-1

def idealize(p):
    # 9 classical events: abort; accept with a,b,e in {0,1}^3.
    # Preserve Eve's accepted marginal and abort mass, replace both keys by same uniform bit.
    q=[p[0]]+[F(0)]*8
    ix=lambda a,b,e:1+4*a+2*b+e
    for e in range(2):
        mass=sum(p[ix(a,b,e)] for a in range(2) for b in range(2))
        for a in range(2): q[ix(a,a,e)]=mass/2
    return q

def secrecy(p):
    ix=lambda a,b,e:1+4*a+2*b+e
    # accepted subnormalised distribution for K_A,E
    s=[sum(p[ix(a,b,e)] for b in range(2)) for a in range(2) for e in range(2)]
    ideal=[(s[e]+s[2+e])/2 for a in range(2) for e in range(2)]
    return sum(abs(a-b) for a,b in zip(s,ideal))/2

def correctness(p):
    return sum(p[1+4*a+2*b+e] for a in range(2) for b in range(2) for e in range(2) if a!=b)

def rational_distribution(n,rng):
    a=[F(rng.randrange(0,50)) for _ in range(n)]
    if not sum(a): a[0]=F(1)
    return [v/sum(a) for v in a]

def main():
    rng=random.Random(20261126)
    # Bell +/- states have equal two marginals, same photon number, but orthogonal joint states.
    # entries above encode density via signs: actual density is 1/2 [[1,0,0,+/-1],...]
    pp=[[F(0) for _ in range(4)] for _ in range(4)]; pm=[[F(0) for _ in range(4)] for _ in range(4)]
    for mat,s in [(pp,1),(pm,-1)]:
        mat[0][0]=mat[3][3]=F(1,2); mat[0][3]=mat[3][0]=F(s,2)
    trA=lambda R:[[sum(R[2*a+i][2*a+j] for a in range(2)) for j in range(2)] for i in range(2)]
    trB=lambda R:[[sum(R[2*i+a][2*j+a] for a in range(2)) for j in range(2)] for i in range(2)]
    assert trA(pp)==trA(pm)==trB(pp)==trB(pm)==[[F(1,2),0],[0,F(1,2)]]
    assert sum(pp[i][j]*pm[j][i] for i in range(4) for j in range(4))==0
    diff=[[pp[i][j]-pm[i][j] for j in (0,3)] for i in (0,3)]
    assert cq_block_norm(diff)==1
    print('Bell +/- negative control: identical signal and leakage marginals, joint D=1 (exact).')
    # Private memory counterexample: first output constant, memory stores secret vs reset;
    # later output reads memory. Classical maps are valid quantum channels on diagonal states.
    first_act=[F(1,2),F(0),F(0),F(1,2)] # joint (secret, memory)
    first_ref=[F(1,2),F(0),F(1,2),F(0)]
    assert tv(first_act,first_ref)==F(1,2)
    # A worst-case secret x=1 makes device memory channels perfectly distinguishable.
    assert tv([F(0),F(1)],[F(1),F(0)])==1
    print('Memory negative control: visible first signal identical; worst-case memory-map D=1; later leaked joint D=1/2.')
    # Exact stochastic hybrids on 4-state memory, including state-dependent transitions.
    for _ in range(200):
        A=[stochastic(4,rng) for _ in range(5)]; B=[stochastic(4,rng) for _ in range(5)]
        p=rational_distribution(4,rng); q=rational_distribution(4,rng)
        defects=[normdiff(a,b) for a,b in zip(A,B)]
        for j in range(5):
            assert tv(apply(B[:j]+A[j:],p),apply(B[:j+1]+A[j+1:],p))<=defects[j]
        assert tv(apply(A,p),apply(B,q))<=min(F(1),tv(p,q)+sum(defects))
    print('Exact hybrid inequalities: PASS 200 five-round chains (1000 adjacent checks), stateful classical channels.')
    # Joint security idealization and separate criteria, with common abort flag.
    for _ in range(1000):
        p=rational_distribution(9,rng); q=rational_distribution(9,rng); d=tv(p,q)
        assert secrecy(p)<=secrecy(q)+2*d
        assert correctness(p)<=correctness(q)+d
        assert tv(p,idealize(p))<=secrecy(p)+correctness(p)
        assert tv(p,idealize(p))<=tv(q,idealize(q))+2*d
    # Normalized accepted-branch security can differ drastically for tiny acceptance probability.
    s=F(1,10**12); q=[1-s]+[F(0)]*8; p=q.copy()
    q[1]=q[7]=s/2; p[1]=s
    assert tv(p,q)==s/2 and secrecy(p)==s/2 and secrecy(q)==0
    print('Flagged-state transfer: PASS 1000 exact pairs; rare-acceptance negative control confirms weighting.')
    # Confirm exact prior certificate source integrity.
    data=json.loads((HERE/'inputs'/'phase5_certificates.json').read_text()); cfg=data['config']
    record=json.loads((HERE/'inputs'/'finite_key_exact.json').read_text())
    assert record['phase5_sha256']==hashlib.sha256((HERE/'inputs'/'phase5_certificates.json').read_bytes()).hexdigest()
    for c in data['certificates']: verify(cfg,c)
    assert len(data['certificates'])==28
    print('Phase 5 exact certificates: PASS 28/28; exact Phase 6 record references same certificate SHA256.')
    # Robust intensity example. Every nominal mu_j may vary by at most r_rel*mu_j.
    # This is an assumed interval in a conditional optical model, not a measured value.
    # TV(Poisson(mu),Poisson(nu))<=|mu-nu| by a Poisson coupling.
    mus,ps,ga,gb,K,sig,pp,az,w=parameters(cfg)
    certs={c['name']:c for c in data['certificates']}
    rows=[]
    for rel in (F(0),F(1,10000),F(1,1000)):
        radii=[mu*rel for mu in mus]
        for cap in cfg['lambda_bounds']:
            for method in ('pooled','sector'):
                cs=[certs[f'cap{cap}_pooled']] if method=='pooled' else [certs[f'cap{cap}_sector_{m}'] for m in range(8)]
                penalties=[]
                for c in cs:
                    a,keep,lam,k=decode(c)
                    penalties.append(keep*ps[sig]*az*radii[sig]+sum((max(row)-min(row))*r for row,r in zip(lam,radii)))
                # a global constant shift preserves all GEAT range/variance constants;
                # reuse old predeclared acceptance region expressed in original scores.
                shift=max(penalties)
                r=next(r for r in record['rows'] if r['source']=='WCP' and r['N']==10**12 and r['method']==f'cap{cap}_{method}')
                raw=F(r['raw_lower'])-r['N']*shift
                ell=max(0,raw.numerator//raw.denominator)
                assert ell<=r['ell']
                if rel==0: assert ell==r['ell']
                rows.append(dict(relative_intensity_radius=str(rel),multiplier_cap=cap,method=method,N=r['N'],global_entropy_shift_upper_exact=str(shift),global_entropy_shift_upper=dec(shift,12,True),nominal_certified_bits=r['ell'],robust_certified_bits=ell,robust_rate_lower=dec(F(ell,r['N']),15),note='conditional ideal optical model; same nominal acceptance region; no actual calibration or drift completeness bound'))
    with (HERE/'robust_intensity_example.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    print('Robust intensity constant-shift arithmetic: PASS',len(rows),'rows; radius=0 exactly reproduces stored key lengths.')
    for r in rows:
        if r['relative_intensity_radius']=='1/10000': print('Example',r['multiplier_cap'],r['method'],'shift',r['global_entropy_shift_upper'],'robust bits',r['robust_certified_bits'],'rate',r['robust_rate_lower'])
    # Budget calculation: conservative separate criteria transfer 3 delta, no extra costs.
    total=F(1,10**8); ref=F(8,10**9); budget=(total-ref)/3
    assert budget==F(1,1500000000)
    with (HERE/'reduction_budget.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['N','reference_epsilon','target_epsilon','max_total_reduction_exact','max_mean_round_defect_exact','max_mean_round_defect_display','conditions'])
        for N in (10**8,10**10,10**12,10**14):
            wr.writerow([N,str(ref),str(total),str(budget),str(budget/N),f'{float(budget/N):.9e}','zero initialization/postprocessing defect and no extra budget for calibration or authentication'])
    print('Exact conservative total reduction budget:',budget,'mean at N=10^12:',budget/10**12)
    print('No hardware data, no measured delta, no device certification. All tests are algebraic or illustrative.')
if __name__=='__main__':main()
