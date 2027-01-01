"""Restricted local spin/ghost collision, Ramond centre and matched-strip checks.
This is not a complete sewn amplitude or a numerical determination of c_half.
"""
from fractions import Fraction as Q
from itertools import product
import sympy as s

# Five free H bosons: two tangent, three normal; separate superghost phi.
# A sign convention for chirality (reversing all three normal signs gives same counts).
UD=[(1,1),(-1,-1)]
DOT=[(1,-1),(-1,1)]
N0=[u for u in product((1,-1),repeat=3) if u.count(-1)%2==0]
N1=[tuple(-x for x in u) for u in N0]
def half(u): return tuple(Q(a,2) for a in u)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def pw(a,qa,b,qb): return dot(a,b)-qa*qb
theta=[half(a+b) for a,b in product(UD,N0)]
lam=[half(a+b) for a,b in product(DOT,N1)]
w=[half(a+(0,0,0)) for a in DOT]
mu=[half((0,0)+a) for a in N0]
def exponents(A,qa,B,qb):
    return {pw(a,qa,b,qb) for a,b in product(A,B)}
assert exponents(theta,Q(-1,2),w,-1)=={Q(-1,2)}
assert exponents(theta,Q(-1,2),mu,Q(-1,2))=={Q(-1,2),Q(1,2)}
assert exponents(lam,Q(-1,2),w,-1)=={-1,0}
assert exponents(lam,Q(-1,2),mu,Q(-1,2))=={-1,0}
# Same-chirality theta--lambda elementary picture -1 current products can
# have tangent-vector poles (they are not the full complex charge algebra).
mixed=[]
for a,b in product(theta,lam):
    e=pw(a,Q(-1,2),b,Q(-1,2))
    if e==-1:
        v=tuple(x+y for x,y in zip(a,b))
        assert sum(abs(x) for x in v)==1 and v[2:]==(0,0,0)
        mixed.append((a,b))
assert len(mixed)==16
# Normal-neutral local matter PCO projected component. Its normal psi charge
# cancels theta+mu, while the tangent spin remains that of theta.
count=0
for a,b in product(theta,mu):
    v=tuple(-(x+y) for x,y in zip(a[2:],b[2:]))
    if sum(abs(i) for i in v)!=1: continue
    v=(0,0)+v
    # All powers containing p cancel; only z**(-1/2) remains.
    assert pw(v,1,a,Q(-1,2))==0
    assert pw(v,1,b,Q(-1,2))==0
    assert pw(a,Q(-1,2),b,Q(-1,2))==Q(-1,2)
    count+=1
assert count==24
# PCO matter: normal dX times momentum at mixed insertion yields coefficient
# magnitude sqrt(alpha') k/4 = chi/2 (overall ordered cocycle omitted).
al,chi,p,q,z=s.symbols('alpha_prime chi p q z', positive=True)
k=2*chi/s.sqrt(al)
assert s.simplify(s.sqrt(al)*k/4-chi/2)==0
C=chi/2
K=lambda p:C*z**(-s.Rational(1,2))/p
# In QP's NE projection the same local matter coefficient multiplies eta E.
# xi(p) eta(0) = 1/p, with the same common cocycle; the BRST-oriented
# vertical pair carries the compensating sign to the horizontal difference.
vertical=C*z**(-s.Rational(1,2))*(1/p-1/q)
assert s.simplify(K(p)-K(q)-vertical)==0
assert K(z)==C/z**s.Rational(3,2)
assert K(z).subs({z:s.Rational(1,16),chi:2})==64
assert K(s.Rational(1,4)).subs({z:s.Rational(1,16),chi:2})==16
r=s.symbols('r',positive=True)
u=s.symbols('u',real=True)
arc_int=lambda exponent:s.simplify(s.integrate(s.I*r**(1+exponent)*s.exp(s.I*(1+exponent)*u),(u,0,s.pi)))
assert s.simplify(arc_int(-s.Rational(3,2))-2*(1+s.I)/s.sqrt(r))==0
assert s.simplify(arc_int(-s.Rational(1,2))-2*(s.I-1)*s.sqrt(r))==0
# Six gamma matrices from SWY A.6--7; actual b0G numerator and canonical
# quadratic forms. Only common Euclidean phase/norm is suppressed.
def eps3(a,i,j):
    return int(s.LeviCivita(a,i,j))
def eta(a,bar=False):
    return s.Matrix(4,4,lambda i,j:eps3(a,i,j) if i<3 and j<3
                    else (1 if bar else -1)*int(j==a) if i==3 and j<3
                    else (-1 if bar else 1)*int(i==a) if j==3 and i<3 else 0)
A=[eta(i) for i in range(3)]+[s.I*eta(i,True) for i in range(3)]
B=[-eta(i) for i in range(3)]+[s.I*eta(i,True) for i in range(3)]
x=s.symbols('x1:7', real=True)
h=sum(t*t for t in x)
a=sum((x[i]*A[i] for i in range(6)),s.zeros(4))
b=sum((x[i]*B[i] for i in range(6)),s.zeros(4))
assert s.simplify(a*b-h*s.eye(4))==s.zeros(4)
M=b/2
N=a/2
assert s.simplify(M*N-h*s.eye(4)/4)==s.zeros(4)
# R-R compact vertex A_R must be odd in chi whenever total exact theta
# count 0,4,8 and no lifted lambda: centre of SU(4).
def minchi(t,l,re):
    target=-(t-l+re)%4
    return {0:0,2:1}.get(target)
assert all(minchi(t,0,2)==1 for t in (0,4,8))
assert minchi(2,0,2)==minchi(6,0,2)==0
assert minchi(8,0,4)==0
# Exact tensor contraction of canonical numerator with an allowed regular
# odd two-R vertex. It scales as h. The formal two-strip epsilon contraction
# has the same single h, not h^2, so graph topology / momentum exclusions matter.
assert s.simplify(s.trace(a*M))==2*h
econtract=s.simplify(sum(s.LeviCivita(i,j,k,l)*M[i,j]*M[k,l] for i,j,k,l in product(range(4),repeat=4)))
assert s.simplify(econtract/h) in (2,-2)
# Proper time integrals with a fixed common L.
T,L,H=s.symbols('T L H',positive=True)
assert s.integrate(H*s.exp(-H*T),(T,L,s.oo))==s.exp(-H*L)
u0,v0=s.symbols('u v')
mark=s.integrate((v0-H*T*u0)*s.exp(-H*T),(T,L,s.oo))
assert s.simplify(mark-s.exp(-H*L)*((v0-u0)/H-u0*L))==0
assert s.simplify(s.limit(H*mark,H,0,dir='+')-(v0-u0))==0
assert s.limit(H*mark.subs(v0,u0),H,0,dir='+')==0
assert s.integrate(H*T*s.exp(-H*T),(T,0,s.oo))==1/H
print('OPE exponents: theta-W -1/2, theta-mu ±1/2, lambda-W/mu -1 or 0')
print('Normal PCO projected charges:',count,'; mixed current tangent pole entries:',len(mixed))
print('Local raised-vs-vertical matching / branch primitive exact')
print('Actual M,N Clifford, compact R odd-centre bound, formal two-strip epsilon=',econtract)
print('Matched mass/numerator transport cancels 1/h; unmatched residue v-u')
