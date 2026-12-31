"""Exact signed exterior check of the known SWY active auxiliary trace."""
import sympy as s
from collections import defaultdict
# Exterior basis sorted by indices, with SymPy polynomial coefficients.
def clean(p):
    return {k:s.expand(v) for k,v in p.items() if s.expand(v)!=0}
def add(*ps):
    d=defaultdict(lambda:0)
    for p in ps:
        for k,v in p.items(): d[k]+=v
    return clean(d)
def mul(p,q):
    d=defaultdict(lambda:0)
    for i,a in p.items():
        for j,b in q.items():
            if set(i)&set(j):continue
            d[tuple(sorted(i+j))]+=(-1)**sum(x>y for x in i for y in j)*a*b
    return clean(d)
def scale(p,c):return clean({k:c*v for k,v in p.items()})
def de(p,j):
    return clean({tuple(x for x in k if x!=j):(-1)**k.index(j)*v for k,v in p.items() if j in k})
def db(p,x):return clean({k:s.diff(v,x) for k,v in p.items()})
A=s.symbols('a0:7')
phi,x=s.symbols('phi x')
M=s.diag(1,1,1,1,1,1,1)
M[3,3]=M[4,4]=M[5,5]=M[6,6]=0
M[3,4]=M[4,3]=M[5,6]=M[6,5]=-s.Rational(1,2)
Mi=M.inv()
T=s.diag(0,0,0,1,-1,-1,1)
assert T.T*M+M*T==s.zeros(7)
assert Mi*T.T+T*Mi==s.zeros(7)
y=[{(i,):1} for i in range(7)]
lam={(7,):1}
def Q(p):
    out={}
    for i,a in enumerate(A):
        out=add(out,scale(de(p,i),a))
        out=add(out,mul(scale(y[i],phi*T[i,i]),db(p,a)))
    return add(out,mul(lam,db(p,x)))
def D(p):
    return add(*(scale(de(db(p,A[b]),a),Mi[a,b]) for a in range(7) for b in range(7) if Mi[a,b]!=0))
# Deliberately exercise charged conjugate, neutral, and normal directions.
fixtures=[{():1},{():x**2},*y,lam]
fixtures+= [{():a} for a in A]
fixtures += [mul(y[i],mul(y[j],{():A[k]*x})) for i in range(7) for j in range(i+1,7) for k in range(7)]
fixtures += [mul(p,mul(lam,{():phi*A[i]**2})) for p in y for i in range(7)]
for p in fixtures:
    assert add(D(Q(p)),Q(D(p)))=={},p
h=x**2
psi=add(*(scale(y[a],M[a,b]*A[b]*h) for a in range(7) for b in range(7) if M[a,b]!=0))
V=Q(psi)
assert Q(V)=={} # gauge invariant
assert D(psi)=={():7*h}
assert D(V)==scale(Q({():h}),-7)
# The exact insertion of V into the leading auxiliary Gaussian:
# linear rigid ghost term -1/2 y* M^-1 <∂A V>.
# Its y-divergence at fixed bosonic E is -D V/2; heat terms differentiate to zero here.
E=s.symbols('E0:7')
trace=scale(D(V),-s.Rational(1,2))
assert trace=={(7,):7*x}
assert all(not v.has(*A,*E) for v in trace.values())
# A charge-deformation covariance can change the induced trace, independently of V.
# For a model G2 term y* times y times χλ, the divergence can have permitted weight 5/2.
print('SWY auxiliary anticommutator:',len(fixtures),'exact exterior fixtures; example DΨ=7h and -DV/2=7xλ')
