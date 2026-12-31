"""Exact finite source reduction and independent odd Gaussian calculation."""
import sympy as s
from collections import defaultdict
from itertools import permutations
I=s.I
m,r=s.symbols('m r', positive=True)
mom={}
for p in [-1,1,3]:
    mom[p]=s.simplify(s.exp(-m*m)/(s.sqrt(s.pi)*m)*(s.integrate(r**(p+1)*s.exp(-r*r+2*m*r),(r,0,s.oo))-s.integrate(r**(p+1)*s.exp(-r*r-2*m*r),(r,0,s.oo)))).rewrite(s.erf)
assert s.simplify(mom[-1]-s.erf(m)/m)==0
assert s.simplify(mom[1]-(m+1/(2*m))*s.erf(m)-s.exp(-m*m)/s.sqrt(s.pi))==0
assert s.simplify(mom[3]-(m**3+3*m+3/(4*m))*s.erf(m)-(m*m+s.Rational(5,2))*s.exp(-m*m)/s.sqrt(s.pi))==0
p0,p1,p2=s.symbols('p0 p1 p2')
G=p2*mom[3]+(p1-3*p2)*mom[1]+(p0-p1+p2)*mom[-1]
Gc=(p2*m**3+p1*m+(p0-p1/2+p2/4)/m)*s.erf(m)+(p2*m*m+p1-p2/2)*s.exp(-m*m)/s.sqrt(s.pi)
assert s.simplify(G-Gc)==0
assert s.simplify(s.limit(Gc,m,0)-2*p0/s.sqrt(s.pi))==0
assert s.simplify(s.limit(Gc.subs(p2,0)/m,m,s.oo)-p1)==0
assert s.simplify(s.limit(Gc/m**3,m,s.oo)-p2)==0
j=s.symbols('j',real=True)
small=s.series(Gc.subs({p2:0,p0:0}),m,0,6).removeO()
assert s.simplify(small-p1/s.sqrt(s.pi)*(4*m**2/3-4*m**4/15))==0
# Laguerre counterexample orthogonal to first two radial moments.
L2=s.assoc_laguerre(2,s.Rational(1,2),r*r)
print('L2:',L2)
for n in [0,1,2]:
    rel=s.simplify(s.integrate(r**(2*n+2)*s.exp(-r*r)*L2,(r,0,s.oo))/s.integrate(r**(2*n+2)*s.exp(-r*r),(r,0,s.oo)))
    assert rel==[0,0,1][n]
# Independent Grassmann algebra (η0..2 ψ0..2).
N=3
x=s.symbols('x:3',real=True)
D=s.symbols('D:3')
K=s.symbols('K:3',real=True)
g,gp,R=s.symbols('g gp R',real=True)
def mon(seq,c=1):
    if len(set(seq)) != len(seq): return {}
    sign=(-1)**sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))
    return {tuple(sorted(seq)):sign*c}
def add(*args):
    out=defaultdict(lambda:0)
    for a in args:
        for t,c in a.items():out[t]+=c
    return {t:s.expand(c) for t,c in out.items() if c!=0}
def mul(a,b):
    return add(*(mon(u+v,c*d) for u,c in a.items() for v,d in b.items()))
def scale(c,a):return {t:c*v for t,v in a.items()}
Expo={():1}
for i in range(N):
    Expo=mul(Expo,add({():1},mon([i,N+i],I)))
full=tuple(range(2*N));norm=Expo[full]
def avg(a):return s.simplify(mul(a,Expo).get(full,0)/norm)
Qv={}
for i in range(N):
    for j in range(N):
        Qv=add(Qv,
            mon([j,N+i],g*D[i]*x[j]),
            mon([i,N+i],-g*D[j]*x[j]),
            mon([i,j,N+i,N+j],-g))
        for k in range(N):
            Qv=add(Qv,mon([N+k,i,j,N+i],gp*x[k]*x[j]/R))
A=avg(Qv)
expect=s.I*(N-1)*g*sum(D[i]*x[i] for i in range(N))-N*(N-1)*g-(N-1)*gp*sum(a*a for a in x)/R
assert s.simplify(A-expect)==0
A_lin=s.simplify(A.subs(dict(zip(D,[-I*v for v in x]))))
A_fi=s.simplify(A.subs(dict(zip(D,[-I*(x[i]-K[i]) for i in range(N)]))))
assert s.simplify(A_lin-A_fi-(N-1)*g*sum(K[i]*x[i] for i in range(N)))==0
print('Exact Grassmann average:',A)
# Radial singular-limit correction: e^-x²/2 and x=√2 W.
# In scaled W variables QV average =2√2(r−1/r), first order insertion has minus sign.
Rdelta=2*s.sqrt(2)*(r-1/r)
for n in range(3):
    v=s.simplify(s.integrate(r**(2*n+2)*s.exp(-r*r)*Rdelta,(r,0,s.oo))/s.integrate(r**(2*n+2)*s.exp(-r*r),(r,0,s.oo)))
    assert s.simplify(v-2*s.sqrt(2)*s.gamma(n+2)/s.gamma(n+s.Rational(3,2))*n/(n+1))==0
print('All exact finite-source, Laguerre, exterior-algebra and moment checks passed.')
