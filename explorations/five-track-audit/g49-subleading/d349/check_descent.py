"""D349. Exterior-algebra test of charged logarithm descent, independently of D347 code."""
import sympy as s
from itertools import combinations
from math import factorial
from collections import defaultdict

# Polynomials in 8 ordered Grassmann generators. Coefficients exact complex rationals.
def plus(*terms):
    ans=defaultdict(lambda:0)
    for c,t in terms:
        for q,v in t.items():
            ans[q]+=c*v
    return {q:s.expand(v) for q,v in ans.items() if s.expand(v)!=0}

def wedge(a,b):
    return plus(*[(v*w*(-1)**sum(i>j for i in q for j in r),
                   {tuple(sorted(q+r)):1})
                  for q,v in a.items() for r,w in b.items() if set(q).isdisjoint(r)])
def diff(a,i):
    return {q[:q.index(i)]+q[q.index(i)+1:]:v*(-1)**q.index(i) for q,v in a.items() if i in q}
def dot(A,B):
    return plus(*[(1,wedge(u,v)) for u,v in zip(A,B)])
def sq(a):
    return wedge(a,a)

# Orthonormal basis of alternating forms, Pfaffian -1 or +1 with a common sign.
forms=[]
for phase in [1,s.I]:
    for j in range(3):
        m=s.zeros(4)
        m[(j+1)%3,(j+2)%3]=phase
        m[3,j]=s.conjugate(phase)
        forms.append(m-m.T)
L=[{(i,4+j):s.I*m[i,j]/2 for i in range(4) for j in range(4) if m[i,j]} for m in forms]
LL=dot(L,L)
def axes(v):
    h=sum(x*x for x in v)
    Z=plus(*zip(v,L))
    R=plus((3,sq(Z)),(-h/2,LL))
    x,y=[{(i+o,j+p):2*M[i,j] for i,j in combinations(range(4),2) if M[i,j]}
           for o,p in [(0,0),(4,4)] for M in [sum((c*m for c,m in zip(v,forms)),s.zeros(4))]]
    assert R==plus((1,sq(Z)),(s.Rational(1,4),wedge(x,y)))
    assert sq(sq(Z))=={tuple(range(8)):s.Rational(factorial(4),16)*h*h}
    rows=[]
    probe={}
    for i in range(8):
        U=[diff(l,i) for l in L]
        A=diff(Z,i)
        C=dot(U,L)
        # D=J d_lambda+(d_lambda L)/2 . d_chi. R=3Z²-h L²/2.
        dR=plus((3,wedge(Z,C)),(-s.Rational(1,2),wedge(A,LL)))
        # Coefficients at J^0 lambda^5, J^1 lambda^3, J^2 lambda of the
        # leading connected log J²/h²+2JZ/h³+R/h⁴, denominators cleared.
        assert not plus((h,dR),(-4,wedge(A,R)))
        assert not plus((1,diff(R,i)),(h,C),(-6,wedge(A,Z)))
        assert not plus((-2,A),(2,diff(Z,i)))
        # Same jets on P1 J²/h + P2 J Z/h² + P3 R/h³
        a0=plus((h,dR),(-3,wedge(A,R)))
        a1=plus((h/2,C),(-2,wedge(A,Z)))
        b1=diff(R,i)
        for q in sorted(set(a0)|set(a1)|set(b1)|set(A)):
            if i==0 and h==1 and q in ((1,6,7),(3,4,7),(3,5,6)):
                probe[q]=[a1.get(q,0),b1.get(q,0)]
            rows.append([-A.get(q,0),A.get(q,0)+a1.get(q,0),b1.get(q,0)+a0.get(q,0)])
    if h==1:
        W=s.Matrix([probe[q] for q in ((1,6,7),(3,4,7),(3,5,6))])
        assert W==s.Matrix([[0,1],[-1,3],[1,-2]])/2
        assert s.Matrix([[0,-8,8]])*W==s.Matrix([[8,-20]])
        assert W.rank()==2 and W[0,:]==W[1,:]+W[2,:]
        print("one photon",W,"weight",s.Matrix([[0,-8,8]])*W)
    return s.Matrix(rows)

for v in [(1,0,0,0,0,0),(1,2,3,4,-1,-2)]:
    a=axes(list(map(s.Integer,v)))
    print(v,'rank',a.rank(),'witnesses')
    indices=a.T.rref()[1]
    print(a[list(indices),:])
    assert a.rank()==3
