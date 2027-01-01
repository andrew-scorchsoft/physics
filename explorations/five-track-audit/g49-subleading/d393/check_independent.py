"""Independent Fock-space Clifford, LSZ and cut-incidence checks."""
import itertools
import sympy as s
from collections import Counter
basis={p:[i for i in range(32) if i.bit_count()%2 == p] for p in (0,1)}
def gamma(v, chirality):
    # v=(five contraction, five creation coefficients)
    a,b=v[:5],v[5:]
    source,target=basis[chirality],basis[1-chirality]
    mat=s.zeros(16)
    for j,m in enumerate(source):
        for n in range(5):
            i=m ^ (1<<n)
            sign=(-1)**((m&((1<<n)-1)).bit_count())
            mat[target.index(i),j]+=sign*(a[n] if m&(1<<n) else b[n])
    return mat
p=s.Matrix([1,0,0,0,0,0,0,0,0,0])
q=s.Matrix([0,1,0,0,0,0,0,0,0,0])
r=-(p+q)
u=s.Matrix([0,0,0,0,0,1,0,0,0,0])
# common inactive *covectors* rather than columns
for ch in (0,1):
    P,Q,R=(gamma(v,ch) for v in (p,q,r))
    PP,QQ,RR=(gamma(v,1-ch) for v in (p,q,r))
    assert P*PP == s.zeros(16) and P*QQ+Q*PP==s.zeros(16)
    assert P.rank()==Q.rank()==R.rank()==8
    C=P.row_join(Q).row_join(R)
    assert C.rank()==12 and len(C.T.nullspace())==4
    for x in C.T.nullspace():
        assert x.T*P==x.T*Q==x.T*R==s.zeros(1,16)
    assert P.row_join(gamma(u,ch)).rank()==16 # two cut edges, four legs
    assert P*gamma(u,1-ch)+gamma(u,ch)*PP==s.eye(16)
    assert P.row_join(-P).rank()==8
print("Both chiralities: isolated 3 leg rank 12, 4 common inactive directions; 4 leg counterexample rank 16.")
# Fixed charge convolution: cancellation requires exact matched overlap,
# and fails at one instanton if only tree overlap is removed.
t=s.Symbol('t')
f0,f1,a0,a1,Z0,Z1=s.symbols('f0 f1 a0 a1 Z0 Z1',nonzero=True)
f=f0+t*f1; Z=Z0+t*Z1; A=a0+t*a1
c=f0/Z0+t*(f1/Z0-f0*Z1/Z0**2)
assert s.expand((f-c*Z)*A).coeff(t,1)==0
assert s.simplify(s.expand((f-f0/Z0*Z)*A).coeff(t,1)-(f1-f0*Z1/Z0)*a0)==0
print("Charge-sector one-particle residue requires full exact operator overlap, not a tree overlap.")
# Model with exact zero on q² divisor, but quotient nonzero and shift gives finite q_J contraction.
m,x=s.symbols('m x')
numerator=m*x
assert numerator.subs(m,0)==0 and s.cancel(numerator/m)==x
eps=s.Symbol('eps',positive=True)
assert s.simplify(eps*(1/eps))==1
# stable 6-label bipartitions (anchor soft)
N=set(range(6)); qlabel=0
parts=[]
for size in range(2,5):
    for S in itertools.combinations(range(6),size):
        if qlabel in S:
            parts.append(set(S))
assert len(parts)==25
moving=[S for S in parts if len(S)==2]
assert len(moving)==5
for S,T in itertools.combinations(moving,2):
    assert all([S&T,S-T,T-S,N-(S|T)])
print("25 stable cuts, 5 moving size-two cuts; pairwise incompatible in one tree.")
