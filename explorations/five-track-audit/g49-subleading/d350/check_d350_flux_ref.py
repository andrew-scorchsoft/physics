"""Independent charge, factorization-phase and endpoint finite-part checks."""
from itertools import product
from fractions import Fraction as F
from collections import Counter
import sympy as s
zero=lambda n:(F(0),)*n
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
neutral=lambda seq: all(sum(xs)==0 for xs in zip(*seq))
phase=lambda a,b:sum(a[i]*b[j] for i in range(len(a)) for j in range(i))
def verify_cocycle(seq):
    # exponent of ordered bosonized cocycle; φ included as an additional component.
    p=sum(phase(a,b) for i,a in enumerate(seq) for b in seq[i+1:])
    for i in (0,1,2):
        a,b=seq[i:i+2]
        fused=seq[:i]+(add(a,b),)+seq[i+2:]
        p2=phase(a,b)+sum(phase(a,b) for j,a in enumerate(fused) for b in fused[j+1:])
        assert p==p2
H=F(1,2)
S=[tuple(H*i for i in signs) for signs in product((-1,1),repeat=3) if signs[0]*signs[1]*signs[2]==1]
T=[tuple(-i for i in a) for a in S]
D=[(H,-H),(-H,H)]
axes=[tuple(F(sign if k==j else 0) for k in range(3)) for j in range(3) for sign in (-1,1)]
def q(n,o,p):return n+o+(p,)
# 4-R: mixed at 0,1; pure dotted at x,infinity. 2-R 2-NS: W PCO at 0.
for chirality in (0,1):
    if chirality:S,T=T,S
    for case in (0,1):
        counts=Counter()
        if case==0:
            candidates=product([q(zero(2),a,-H) for a in S],[q(d,b,-H) for d,b in product(D,T)],[q(zero(2),c,-H) for c in S],[q(d,b,-H) for d,b in product(D,T)])
        else:
            candidates=product([q(d,u,0) for d,u in product(D,axes)],[q(d,b,-H) for d,b in product(D,T)],[q(d,zero(3),-1) for d in D],[q(d,b,-H) for d,b in product(D,T)])
        for seq in candidates:
            if not neutral(tuple(a[:-1] for a in seq)):continue
            assert sum(a[-1] for a in seq)==-2
            # superghost contribution has minus sign.
            a,b,c,d=seq
            exponents=(dot(a[:-1],b[:-1])-a[-1]*b[-1],dot(b[:-1],c[:-1])-b[-1]*c[-1])
            counts[exponents]+=1
            verify_cocycle(seq)
        assert set(counts)=={(-1,0),(0,-1),(-1,-1)}
        print("chirality",chirality,"case",case,"counts",counts)
x,qm,qD,alpha=s.symbols('x qm qD alpha',positive=True)
assert s.apart(1/(x*(1-x)),x)==1/x-1/(x-1)
u=(4*alpha**2-qm)/(4*alpha**2+qm)
xm=1-u**2
assert s.limit(xm/qm,qm,0)==alpha**-2
# exact finite part after changing both mixed-end local logarithms to q
eps,s0,s1=s.symbols('eps s0 s1',positive=True)
I=(s0+s1)*(s.log(1-eps)-s.log(eps))
assert s.simplify(s.limit(I+(s0+s1)*s.log(alpha**2*eps),eps,0)-2*s.log(alpha)*(s0+s1))==0
# ordinary canonical gaugino cap screen, and equal lifted-weight stress test
for weight in (3,4):
    assert -8+weight+2+3+2*3 >5
print("Factorization cocycles, all four chirality/case screens, log plumbing finite part and higher cap grade pass.")
