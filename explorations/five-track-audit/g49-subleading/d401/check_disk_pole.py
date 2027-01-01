"""D401: exact Dirichlet disk closed-collision numerator and finite collar.
Independent Clifford calculation; does NOT compute full PCO/field transport.
Run from any cwd: python check_disk_pole.py.
"""
import itertools
import sympy as S
from functools import reduce

I = S.I
n = 10
half = S.Rational(1, 2)
one = S.eye(32)
z = S.zeros(1,32)
pauli_x = S.Matrix([[0,1],[1,0]])
pauli_y = S.Matrix([[0,-I],[I,0]])
pauli_z = S.diag(1,-1)
i2 = S.eye(2)
G=[]
for j in range(5):
    for a in (pauli_x,pauli_y):
        G.append(S.ImmutableSparseMatrix(S.kronecker_product(
            *([pauli_z]*j+[a]+[i2]*(4-j)))))
for mu,nu in itertools.product(range(n), repeat=2):
    assert G[mu]*G[nu]+G[nu]*G[mu] == (2*one if mu==nu else S.zeros(32))
def vec(*a): return S.Matrix(list(a)+[0]*(n-len(a)))
def slash(a): return sum((ai*gi for ai,gi in zip(a,G)), S.zeros(32))
def rowsum(a): return sum(a,z.copy())
def exact(A): return A.applyfunc(S.expand)
def equal(A,B): assert exact(A-B)==S.zeros(*A.shape)

p=vec(1,I); k=vec(1,0,I)
ell=vec(half,-I*half); q=vec(half,0,-I*half)
h=vec(-half,-I*half,1); j=vec(-half,1,-I*half)
P,K=slash(p),slash(k); s=p.dot(k)
assert p.dot(p)==k.dot(k)==0 and s==1
for l_,q_ in itertools.product((ell,ell+h),(q,q+j)):
    assert l_.dot(l_)==q_.dot(q_)==0
    assert l_.dot(p)==q_.dot(k)==1
# Fixed chirality, generic coefficient row λ in ker(k slash).
r=S.Matrix(1,32,[a+1 if a.bit_count()%2==0 else 0 for a in range(32)])
lam=exact(r*K)
equal(lam*K,z)
assert lam!=z

# Wick: :p·ψ ψ^ν: ψ^ρ -> η^{νρ} p·ψ - p^ρ ψ^ν.
J=[(P*g-p[nu]*one)/2 for nu,g in enumerate(G)]
# Lorentz covariance fixes opposite coefficient-row spin action:
for nu,rho in itertools.product(range(n),repeat=2):
    equal(J[nu]*G[rho]-G[rho]*J[nu],
          (P if nu==rho else S.zeros(32))-p[rho]*G[nu])
# Dot products here are complex Euclidean bilinear, no conjugation.
def test(l_,q_,bare=False):
    L,Q=slash(l_),slash(q_)
    U=[exact(lam*(G[rho]-(0 if bare else k[rho])*Q)) for rho in range(n)]
    T=rowsum(U[rho]*G[rho] for rho in range(n))
    d=10 if bare else 8
    equal(T,d*lam)
    equal(rowsum(k[rho]*U[rho] for rho in range(n)),z)
    if not bare:
        for u in U: equal(u*K,z)
    else:
        assert any(exact(u*K)!=z for u in U)
    pU=rowsum(p[rho]*U[rho] for rho in range(n))
    F=[[exact(k[mu]*U[rho]+U[mu]*p[rho]-(pU if mu==rho else z))
        for rho in range(n)] for mu in range(n)]
    B=[k[nu]*one-J[nu] for nu in range(n)]
    # Common coefficient normalization sqrt8 cancels; bulk residue
    # is evaluated directly rather than inserting the closed formula.
    def project(e):
        return exact(rowsum(e[mu,nu]*(F[mu][rho]*B[nu]*G[rho])
            for mu,nu,rho in itertools.product(range(n),repeat=3)
            if e[mu,nu]!=0))
    eta=S.eye(n)
    e=eta-l_*p.T-p*l_.T
    equal(e*p,S.zeros(n,1))
    assert S.trace(e)==8
    a=l_.dot(k)
    N_eta=project(eta)/d
    N_eps=project(e)/d
    if bare:
        equal(N_eta,-s*lam/2)
        equal(N_eps,-2*s*a*lam-s*lam*L*P/2)
    else:
        equal(N_eta,-s*(lam+lam*Q*P)/2)
        equal(N_eps,-2*s*a*lam-s*lam*(L+Q)*P/2)
    return N_eps

# Two physical dilaton references, two physical dilatino references, one
# deliberately nontransverse spinor benchmark.
n00=test(ell,q); n10=test(ell+h,q); n01=test(ell,q+j)
test(ell+h,q+j)
test(ell,q,bare=True)
equal(n10-n00,-2*s*h.dot(k)*lam-s*lam*slash(h)*P/2)
equal(n01-n00,-s*lam*slash(j)*P/2)
# Chiral traces on a fixed representation (not the trace after k-dependent
# gauge fixing to its eight-dimensional physical kernel).
odd=[a for a in range(32) if a.bit_count()%2]
chtr=lambda A: S.expand(sum(A[a,a] for a in odd))
assert chtr(slash(ell)*P)==16
assert chtr(slash(h)*P)==0
assert chtr(slash(j)*P)==16*j.dot(p)
equal((slash(ell)*P)**2,2*slash(ell)*P)

# Exact finite endpoint (Re s>0, then analytic continuation).
y,v=S.symbols("y v",positive=True)
R=(1-y)/(1+y)
assert S.simplify(S.diff(R**v,y)+2*v*R**v/(1-y*y))==0
# With u=R, the beta primitive has lower limit zero:
u,u0=S.symbols("u u0",positive=True)
primitive=S.integrate(v*u**(v-1)/2,u)
assert S.simplify(primitive-u**v/2)==0
assert S.limit(u0**v/2,v,0,dir="+")==half
assert S.limit(v*u0**v/2,v,0,dir="+")==0
print("Exact transverse OPE: four physical reference pairs; bare benchmark;")
print("trace/projector and beta endpoint checks PASS.")

# Optional diagnostic using the *existing* D392 engine, expressly not an
# independent correlator implementation. Only its finite bulk is run.
# This deliberately leaves ghost-completed dilatino and vertical chains open.
if "--finite-diagnostic" in __import__("sys").argv:
    from pathlib import Path
    import numpy as np
    src=(Path(__file__).resolve().parents[1]/"d392/check_blind_rwall.py").read_text()
    src=src[:src.index("    # dilaton bulk")]
    src += '''
    y=.4; x,w=xgrid(y**.5,24); U=10j*pi
    f1=(Omega2(y,x,1,'eps',10)*w).sum(1)/U
    f2=(Omega2(y,x,1,'ii',10)*w).sum(1)/U
    return f1,f2
'''
    needle="    R=np.einsum('b,lba->la',lam,lo)"
    assert src.count(needle)==1
    corrected=src.replace(needle,needle+'''
    qref=np.zeros(10,complex); qref[0]=1; qref[1]=1j
    qref=qref/np.sum(qref*k)
    R=R-k[:,None]*(lam@sl(qref,lo))[None,:]
    assert np.max(abs(k@R))<1e-8
    assert np.max(abs(R@sl(k,up)))<1e-8
''').replace("U=10j*pi","U=8j*pi")
    bare_ns={}; physical_ns={}
    exec(compile(src,"D392 bulk diagnostic: bare","exec"),bare_ns)
    exec(compile(corrected,"D392 bulk diagnostic: transverse","exec"),physical_ns)
    eb,ib=bare_ns["disc_part"](); ep,ip=physical_ns["disc_part"]()
    print("bare eps, ii:",eb,ib)
    print("physical eps, ii:",ep,ip)
    assert np.max(abs(eb-ep))>.1 and np.max(abs(ib-ip))>.1
