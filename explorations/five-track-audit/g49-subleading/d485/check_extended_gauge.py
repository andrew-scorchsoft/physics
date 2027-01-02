#!/usr/bin/env python3
"""Exact finite BV/Weil and one local mixed ghost Wick fixture; no SFT integration."""
import itertools
import sympy as S

# Exterior algebra with left derivatives, ordinary even coefficients.
class E:
    def __init__(self, z=0):
        self.a = {k:S.expand(v) for k,v in (z.items() if isinstance(z,dict) else [(0,z)]) if v!=0}
        self.a = {k:v for k,v in self.a.items() if v!=0}
    def __add__(self, b):
        b=ee(b); d=self.a.copy()
        for k,v in b.a.items(): d[k]=d.get(k,0)+v
        return E(d)
    __radd__=__add__
    def __neg__(self): return E({k:-v for k,v in self.a.items()})
    def __sub__(self,b): return self+-ee(b)
    def __rsub__(self,b): return ee(b)+-self
    def __mul__(self,b):
        b=ee(b); d={}
        for i,v in self.a.items():
            for j,w in b.a.items():
                if i&j: continue
                sign=(-1)**sum((j&((1<<n)-1)).bit_count() for n in range(i.bit_length()) if i&(1<<n))
                d[i|j]=d.get(i|j,0)+sign*v*w
        return E(d)
    __rmul__=__mul__
    def d(self,n): return E({k^(1<<n):(-1)**(k&((1<<n)-1)).bit_count()*v for k,v in self.a.items() if k&(1<<n)})
    def evend(self,x): return E({k:S.diff(v,x) for k,v in self.a.items()})
    def zero(self): return all(S.simplify(v)==0 for v in self.a.values())
def ee(z): return z if isinstance(z,E) else E(z)
def eq(x,y=0): assert (ee(x)-y).zero(), (ee(x)-y).a

lam,psi,c,theta,thetab=(E({1<<i:1}) for i in range(5))
x,xb,t,phi,gamma,kappa,v=S.symbols('x xb t phi gamma kappa v',real=True)
o=[gamma*t,E(0),-gamma**2*phi,c*theta+gamma*phi*x,-c*thetab-gamma*phi*xb]
ev={x:c*x+gamma*theta,xb:-c*xb+gamma*thetab,t:E(0),phi:E(0),gamma:E(0)}
def deriv(p):
    p=ee(p)
    return sum((d*p.d(i) for i,d in enumerate(o)),E())+sum((d*p.evend(z) for z,d in ev.items()),E())
for p in [lam,psi,c,theta,thetab,x,xb,t,phi]:
    eq(deriv(deriv(p)))
N=lam*psi
y=t*(1+N)
eq(deriv(y),gamma*t*t*psi)
a=S.exp(kappa*t)*(1+kappa*t*N)
ia=S.exp(-kappa*t)*(1-kappa*t*N)
eq(a*ia,1)
craw=ia*c
b=kappa*t*t*psi
eq(deriv(craw),-gamma**2*phi*ia+gamma*craw*b)
print('Strict parent Weil closure, raw ghost rescale and mixed ghost sign PASS')

# Haar-first vs raw-first Gaussian integration.  Unit Gaussian mass;
# raw weight = exp[-kappa (1+N)t], N^2=0.
rhoR=S.exp(kappa**2*v/2)*(1+kappa**2*v*N)
aeff=S.exp(-kappa**2*v/2)*(1-kappa**2*v*N)
eq(rhoR*aeff,1)
QRlam=-kappa*v*(1+N)
QRpsi=E(0)
QHlam=E(0)
bR=kappa*v*(1+kappa**2*v)*psi
logA=-kappa**2*v/2-kappa**2*v*N
qrlog=QRlam*ee(logA).d(0)
eq(qrlog,kappa**3*v**2*psi)
defect=bR-qrlog
eq(defect,kappa*v*psi)
eq((rhoR*QRlam).d(0)+rhoR*bR)
eq((QHlam-QRlam).d(0),defect)
print('Nonzero reduced covariance defect and Haar density pushforward PASS')

# Commuting first-jet algebra: four independently nilpotent variables,
# two PCO b/phi sites and two eta sites.  Exact Gaussian rational coefficients.
class J:
    def __init__(self,z):
        self.c={k:S.sympify(v) for k,v in z.items()} if isinstance(z,dict) else {0:S.sympify(z)}
    def __add__(self,b):
        b=jb(b); d=self.c.copy()
        for k,v in b.c.items():d[k]=d.get(k,0)+v
        return J(d)
    __radd__=__add__
    def __neg__(self):return J({k:-v for k,v in self.c.items()})
    def __sub__(self,b):return self+-jb(b)
    def __rsub__(self,b):return jb(b)+-self
    def __mul__(self,b):
        b=jb(b); d={}
        for i,x in self.c.items():
            for j,y in b.c.items():
                if not i&j:d[i|j]=d.get(i|j,0)+x*y
        return J({k:S.expand(v) for k,v in d.items()})
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:
            c=self.c[0]; t=(self-c)*(1/c); out=J(0); term=J(1)
            for k in range(5):
                out+=S.binomial(n,k)*term;term*=t
            return c**n*out
        r=J(1)
        for k in range(n):r*=self
        return r
def jb(a):return a if isinstance(a,J) else J(a)
def det(M):
    d=J(0)
    for p in itertools.permutations(range(len(M))):
        t=J((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p))))
        for i,j in enumerate(p):t*=M[i][j]
        d+=t
    return d
I=S.I
a=J({0:5,1:1});b=J({0:6,2:1});A=J({0:5,4:1});B=J({0:6,8:1})
xs=[0,0,1,2,7]
C=det([[(a-z)**(-2 if i==1 else -1) for i,z in enumerate(xs)],[(b-z)**(-2 if i==1 else -1) for i,z in enumerate(xs)],[1,0,1,1,1],[0,1,1,2,7],[0,0,1,4,49]])
ETA=det([[(jb(q)-tt)**-2 for tt in [1,4-I,7]] for q in [0,A,B]])
P=(a-b)**-4
for w in [a,b]:
    for zz,ex in [(1,4),(2,2),(3,1),(4+I,1),(4-I,4)]:P*=(w-zz)**ex
F=C*ETA*P
value=S.simplify((F.c[3]+2*F.c[9]+2*F.c[6]+4*F.c[12])/16)
assert value==(69158253300-105117840600*I)/289
# Ghost/picture and real-modulus count for c*,Y,W,anti-mu,closed Lambda.
assert 3+0+1+1+1-(4+2-3)==3
assert -1-1-1-S.Rational(1,2)-S.Rational(3,2)+3==-2
assert sum([0,-2,-1,-S.Rational(1,2),-S.Rational(1,2),-2,2,2,0])==-2
# Independent ordinary symbolic derivative (no jet algebra).
aa,bb,AA,BB=S.symbols('aa bb AA BB')
CC=5880*(aa-bb)/(aa**2*bb**2*(aa-7)*(aa-2)*(aa-1)*(bb-7)*(bb-2)*(bb-1))
EE=S.Matrix([[1/(S.S(q)-tt)**2 for tt in [1,4-I,7]] for q in [0,AA,BB]]).det(method='berkowitz')
PP=(aa-bb)**-4
for w in [aa,bb]:
    for zz,ex in [(1,4),(2,2),(3,1),(4+I,1),(4-I,4)]: PP*=(w-zz)**ex
FF=CC*PP
f=[S.simplify((S.diff(FF,*d) if d else FF).subs({aa:5,bb:6})) for d in [(),(aa,),(bb,),(aa,bb)]]
e=[S.simplify((S.diff(EE,*d) if d else EE).subs({AA:5,BB:6})) for d in [(),(AA,),(BB,),(AA,BB)]]
assert S.simplify((f[3]*e[0]+2*f[1]*e[2]+2*f[2]*e[1]+4*f[0]*e[3])/16-value)==0
print('Actual allowed one-RNS marked mixed ghost horizontal component:',value)
print('All finite identities PASS; no complete physical source or c_half evaluated.')
