"""Exact Clifford residue and ordered Page-source fixture for D393."""
from itertools import combinations
import random
import sympy as s

N=5
basis=list(range(1<<N))
ev=[i for i in basis if i.bit_count()%2==0]
od=[i for i in basis if i.bit_count()%2==1]
A=[];C=[]
for j in range(N):
    ann=s.zeros(1<<N);cre=s.zeros(1<<N)
    for x in basis:
        sign=(-1)**(x&((1<<j)-1)).bit_count()
        if x&(1<<j): ann[x^(1<<j),x]=sign
        else:cre[x|(1<<j),x]=sign
    A.append(ann);C.append(cre)
I=s.eye(1<<N);Z=s.zeros(1<<N)
for i in range(N):
    for j in range(N):
        assert A[i]*A[j]+A[j]*A[i]==Z
        assert C[i]*C[j]+C[j]*C[i]==Z
        assert A[i]*C[j]+C[j]*A[i]==(I if i==j else Z)

def slash(a,b):
    return sum([a[j]*A[j]+b[j]*C[j] for j in range(N)],Z)

def im(m):return m.extract(ev,od)
def out(m):return m.extract(od,ev)
def rank_all(moms):return s.Matrix.hstack(*[im(p) for p in moms]).rank()

# 1,2,3-leg pure-DD momentum conservation; arbitrary spin/polarization
p=A[0];q=A[1]
assert im(p).rank()==out(p).rank()==8
assert rank_all([Z])==0
assert rank_all([p,-p])==8
assert rank_all([p,2*p,-3*p])==8
assert rank_all([p,q,-p-q])==12
assert s.Matrix.vstack(out(p),out(q)).rank()==12
assert (out(p)*im(p))==s.zeros(16)
assert (out(q)*im(q))==s.zeros(16)
assert (out(p+q)*im(p+q))==s.zeros(16)
# 20 rational isotropic 2-planes; chosen via arbitrary annihilators
# and a skew B transform into mixed contraction/creation momenta.
rng=random.Random(491392)
Ntested=0
for _ in range(20):
    a=s.Matrix([rng.randrange(-2,3) for j in range(N)])
    b=s.Matrix([rng.randrange(-2,3) for j in range(N)])
    B=s.Matrix(N,N,lambda i,j:rng.randrange(-1,2) if i<j else 0);B=B-B.T
    if s.Matrix.hstack(a,b).rank()!=2:continue
    p=slash(a,B*a);q=slash(b,B*b)
    assert p*p==q*q==Z and p*q+q*p==Z
    assert rank_all([p,q,-p-q])==12
    Ntested+=1
# Pure contractions not assumed: purely creation and mixed charts also pass.
for p,q in [(C[0],C[1]),(A[0],C[1]),(A[0]+C[1],A[1]-C[0])]:
    assert p*p==q*q==Z and p*q+q*p==Z
    assert rank_all([p,q,-p-q])==12

# Generic non-orthogonal null momenta span the full chiral space.
p=A[0];q=C[0]
assert rank_all([p,q,-p,-q])==16
assert p*q+q*p==I

# Stable generic first-soft tree partitions for q+four open+one bulk.
labels=['q','B','p1','p2','p3','p4'];S=set(labels)
# choose unique representative containing q
cuts=[set(c) for n in range(2,len(S)-1) for c in combinations(labels,n) if 'q' in c]
assert len(cuts)==25
moving=[x for x in cuts if len(x)==2]
assert len(moving)==5
# Bipartitions compatible iff at least one intersection is empty.
def compat(U,V):return not all((U&V,U&(S-V),(S-U)&V,(S-U)&(S-V)))
assert not any(compat(u,v) for u,v in combinations(moving,2))

# Scalar frame: hyperbolic metric in normalised real x,y increments;
# kinetic term ((da)^2+(dd)^2)/(1+d)^2. Explicit Christoffels.
a,d=s.symbols('a d',real=True);X=[a,d]
g=s.eye(2)/(1+d)**2;gi=g.inv()
G=[[[s.simplify(sum(gi[k,l]*(s.diff(g[l,j],X[i])+s.diff(g[i,l],X[j])-s.diff(g[i,j],X[l])) for l in range(2))/2).subs(d,0) for j in range(2)] for i in range(2)]for k in range(2)]
assert G==[[[0,-1],[-1,0]],[[1,0],[0,-1]]]
# Leading cubic finite coordinate fusions (-Gamma): aa -> -d;
# ad -> +a; dd -> +d, so UV ->0 for U=a+i*d, V=a-i*d.
U=s.Matrix([1,s.I]);V=s.Matrix([1,-s.I])
fusion=s.Matrix([-sum(G[k][i][j]*U[i]*V[j] for i in range(2) for j in range(2)) for k in range(2)])
assert s.simplify(fusion)==s.zeros(2,1)
# First-A charge Ward relation for hard A,D, plus known scalar rotation.
B,F,D=s.symbols('B F D');Aw=B*F;Aaa=B*Aw-D;Aad=B*D+Aw
assert s.expand(Aaa+s.I*Aad-(B+s.I)*(Aw+s.I*D))==0
assert s.expand(Aaa-s.I*Aad-(B-s.I)*(Aw-s.I*D))==0

# Leading Coulomb kernel and residue subtraction: radial -Delta Green in 6D.
r=s.symbols('r',positive=True);Omega=s.pi**3;Green=1/(4*s.pi**3*r**4)
assert s.simplify(Omega*r**5*s.diff(Green,r))==-1
# An EOM numerator on q-only massless pole is a *regular* current; q contraction vanishes.
Q2,t,kappa,c=s.symbols('Q2 t kappa c')
assert s.cancel(t*kappa*Q2*c/Q2).subs(t,0)==0

print(f'Exact pure-DD 1/2/3-leg ranks, {Ntested+3} independent isotropic two-plane fixtures; 4-leg rank16; 25 cuts/5 moving cuts; scalar connection and charge ordering; Coulomb flux and finite contact passed.')
