"""Exact graded-algebra and neutral flux checks for the D391 Page axion ledger.
No claim that a physical string matching cycle fulfils the regularity premise.
"""
from collections import defaultdict
from fractions import Fraction as Q
import sympy as s

# Formal graded-commutative exterior algebra (degree >10 =0).
degrees = {'x':0, 'lam':0, 'B':2, 'f':2, 'C2':2, 'C4':4,
           'P2':2, 'P4':4, 'a':1, 'H':3, 'K2':3, 'K4':5,
           'L2':3, 'L4':5, 'l':1}
d_generators = {'x':'a','lam':'l','B':'H','C2':'K2','C4':'K4','P2':'L2','P4':'L4'}
class Form:
    def __init__(self, val=0):
        if isinstance(val,dict): self.terms={k:Q(v) for k,v in val.items() if v}
        elif isinstance(val,str): self.terms={(val,):Q(1)}
        else: self.terms={():Q(val)} if val else {}
    def __add__(self,other):
        o=other if isinstance(other,Form) else Form(other)
        r=defaultdict(Q,self.terms)
        for k,v in o.terms.items(): r[k]+=v
        return Form(dict(r))
    __radd__=__add__
    def __neg__(self): return Form({k:-v for k,v in self.terms.items()})
    def __sub__(self,o): return self+-o
    def __rsub__(self,o): return -self+o
    def __mul__(self,other):
        o=other if isinstance(other,Form) else Form(other)
        r=defaultdict(Q)
        for a,A in self.terms.items():
            for b,B in o.terms.items():
                w=a+b
                if sum(degrees[g] for g in w)>10: continue
                odd=[g for g in w if degrees[g]%2]
                if len(set(odd))!=len(odd): continue
                inv=sum(g>h for i,g in enumerate(odd) for h in odd[i+1:])
                r[tuple(sorted(w))]+=A*B*(-1)**inv
        return Form(dict(r))
    __rmul__=__mul__
    def __truediv__(self,n): return self*Q(1,n)
    def __pow__(self,n):
        r=Form(1)
        for _ in range(n): r=r*self
        return r
    def __eq__(self,other):
        o=other if isinstance(other,Form) else Form(other)
        return self.terms==o.terms
    def __repr__(self): return repr(self.terms)
    def d(self):
        r=Form()
        for w,v in self.terms.items():
            p=0
            for i,g in enumerate(w):
                if g in d_generators:
                    q=Form(v*(-1)**p)
                    for j,h in enumerate(w): q=q*Form(d_generators[g] if i==j else h)
                    r=r+q
                p+=degrees[g]%2
        return r

x,B,f,P2,P4,C2,C4,lam=[Form(i) for i in ('x','B','f','P2','P4','C2','C4','lam')]
dx,H,dP2,dP4,dlam=(g.d() for g in (x,B,P2,P4,lam))
# Sato--Tsuchiya convention: tilde F3 = dC2+x H, tilde F5=dC4+C2 H.
old2=P2-x*B
old4=P4-B*P2+x*B**2/2
F1=dx
F3=dP2-B*dx
F5=dP4-B*dP2+B**2*dx/2
assert old2.d()+x*H==F3
assert old4.d()+old2*H==F5
assert F3.d()+H*F1==0
assert F5.d()+H*F3==0
# WZ four-form in Page potential variables, including arbitrary B.
assert old4+old2*(B+f)+x*(B+f)**2/2 == P4+P2*f+x*f**2/2
# Chern-Simons can be written in terms of dx, with explicit total derivative.
A=P4-B*P2
L=old4*H*old2.d()
new=A*H*dP2+dx*(A*H*B-B**3*dP2/6)
boundary=x*B**3*dP2/6+x**2*B**3*H/4
assert L==new+boundary.d(), (L-new-boundary.d())
# Vary Page x by local infinitesimal lambda and evaluate first order.
# Direct kinetic variation forms:
assert (P2-(x+lam)*B).d()+(x+lam)*H-F3==-B*dlam
assert (P4-B*P2+(x+lam)*B**2/2).d()+(P2-(x+lam)*B)*H-F5==B**2*dlam/2
old2shift=old2-lam*B
old4shift=old4+lam*B**2/2
delta=old4shift*H*old2shift.d()-L
assert delta == dlam*(A*H*B-B**3*dP2/6) + ((x+lam)*B**3*dP2/6+(x+lam)**2*B**3*H/4-boundary).d()
# Exact Page charge independent of B and formula for a unit torus's two fluxes.
b,t=s.symbols('b t')
assert s.expand((b+t)**2/s.Integer(2)-b*(b+t)+b**2/s.Integer(2))==t**2/2
m,n=s.symbols('m n',integer=True)
# In H^*(T4), Chern-square cross terms 2mn; each decomposable 2-plane square zero.
assert (m*n+n*m)/2==m*n

# A charge-neutral exact radial polarization on R^6.  Unit-volume shell CDF.
r,L,K,a=s.symbols('r L K a',positive=True)
u=s.symbols('u')
M=lambda u: (u-1)**2*(3-2*(u-1))
assert M(1)==0 and M(2)==1
assert s.simplify(s.diff(M(u),u)-6*(u-1)*(2-u))==0
assert s.integrate(s.diff(M(u),u),(u,1,2))==1
# Flux is 1 between 2 and L (for L>2), zero outside both shells.
# Gaussian family shows exact Fourier order-of-limits failure for neutral
# density rho_L = a[f(r)-L^-6 f(r/L)].
q=s.symbols('q',positive=True)
hat=a*(s.exp(-q**2/4)-s.exp(-L**2*q**2/4))
assert s.limit(s.limit(hat,q,0),L,s.oo)==0
assert s.limit(s.limit(hat,L,s.oo),q,0)==a
# Even a uniformly tight, bounded distribution can have discontinuous hard mass if recoil changes it.
mass=1+a*(1-s.exp(-L**2*q**2))
assert s.limit(s.limit(mass,q,0),L,s.oo)==1
assert s.limit(s.limit(mass,L,s.oo),q,0)==1+a
# Actual direct bare-source half-order regular tail: a density with two moments
# is uniformly continuous in real q. Here independently check the leading radial
# estimate r^5 integral u^19 exp(-r^2u^2) du = Gamma(10)/(2 r^15).
u=s.symbols('u',positive=True)
assert s.simplify(r**5*s.integrate(u**19*s.exp(-r**2*u**2),(u,0,s.oo))-s.gamma(10)/(2*r**15))==0
print("Page potential/F3/F5/WZ/CS exact exterior algebra, flux and order-of-limits tests passed.")
