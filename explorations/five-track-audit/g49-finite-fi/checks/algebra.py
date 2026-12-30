"""Independent all-rank noncommutative check and rational cubature moments."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
import sympy as sp
import sympy.physics.matrices
I=sp.I
# A free word denotes the indicated matrix chain. Negative letters are
# daggers of rectangular letters 11=I and 12=J. X_1 through X_10 Hermitian.
class A(dict):
    def __add__(a,b):
        if b==0:return a
        r=A(a)
        for w,c in b.items():r[w]=sp.expand(r.get(w,0)+c)
        return r
    __radd__=__add__
    def __neg__(a):return (-1)*a
    def __sub__(a,b):return a+(-b)
    def __rmul__(a,c):return A({w:sp.expand(c*d) for w,d in a.items()})
    def __mul__(a,b):
        out=A()
        for w,c in a.items():
            for v,d in b.items():out[w+v]=sp.expand(out.get(w+v,0)+c*d)
        return out
    @property
    def H(a):
        return A({tuple(-t if abs(t)>10 else t for t in w[::-1]):sp.conjugate(c) for w,c in a.items()})
def tr(a):
    out=defaultdict(int)
    for w,c in a.items():
        canon=min((w[i:]+w[:i] for i in range(len(w))),default=())
        out[canon]+=c
    return {w:sp.expand(c) for w,c in out.items() if sp.expand(c)!=0}
def norm(a):return a*a.H
def br(a,b):return a*b-b*a
X=[A({(m,):sp.S.One}) for m in range(1,13)]
u,v=X[-2:]; X=X[:10]
b1,b2,b3=sp.symbols('b1 b2 b3',real=True)
B=[x-I*y for x,y in zip(X[::2],X[1::2])]
p,q,r,s,f=B
P=[2*I*(br(X[b],X[c])+br(X[a],X[3])) for a,b,c in [(0,1,2),(1,2,0),(2,0,1)]]
# Rebuild W by the notebook Pauli contraction wb[alpha] tau[beta,alpha] w[beta].
col=(u,v.H)
W=[sum(sp.physics.matrices.msigma(j)[b,a]*(col[a]*col[b].H) for a,b in product(range(2),repeat=2)) for j in (1,2,3)]
D=[A({():h}) for h in (b1,b2,b3)]
# Four times C.3/C with shift, before reorganising the longitudinal commutators.
lhs=4*sum(norm(br(x,y)) for x,y in combinations(X,2))+4*sum(norm(x*w) for x in X[4:] for w in col)
lhs+=sum(norm(w-d)+2*(l*(w-d)) for l,w,d in zip(P,W,D))
R=sum(br(y,y.H) for y in B[:4])+norm(u)-norm(v.H)-D[2]
H=br(p,q)-br(r.H,s.H)
z2=-br(p,r)-br(q.H,s.H)
z3=br(p,s)-br(q.H,r.H)
rhs=norm(R)+4*(norm(z2)+norm(z3)+norm(r*u-s.H*v.H)+norm(s*u+r.H*v.H))
rhs+=norm(br(f,f.H))+2*sum(norm(br(f,x)) for y in B[:4] for x in (y,y.H))
rhs+=2*sum(norm(y*w) for y in (f,f.H) for w in col)
def error(sign):
    return tr(rhs+norm(2*H+sign*2*(u*v)+D[0]-I*D[1])-lhs)
print('nonzero trace words on lhs',len(tr(lhs)))
print('corrected residual',error(-1))
assert not error(-1)
res={w:c.subs({b1:0,b2:0,b3:0}) for w,c in error(1).items()}
res={w:c for w,c in res.items() if c!=0}
print('printed residual at b=0 number of distinct trace words',len(res))
assert res==tr(8*(H*(u*v).H+(u*v)*H.H))
print('printed error is 4 Re tr(H† I J) for the unscaled action at b=0')
# Cubature with exact rational moments, cancellation by independent sign flips.
d=6
def moment(e):
    if any(x%2 for x in e):return 0
    order=sum(e)//2
    return F(1,4)*(not order)+F(3,16)*(F(8**order,d) if sum(x>0 for x in e)==1 else int(not order))+F(9,16)*F(8,d)**order
count=0
for e in product(range(6),repeat=d):
    if sum(e)>5:continue
    assert moment(e)==(0 if any(x%2 for x in e) else 3 if max(e)==4 else 1)
    count+=1
print('exact cubature moments through degree five',count)
print('beta moments',F(3,40),F(3*5,4*20*21))
assert 112*F(3*5,4*20*21)==1 and 32**2*20*21==3840*112
