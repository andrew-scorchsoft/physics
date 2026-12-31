"""Exact finite-dimensional checks of POLES.md. Requires SymPy."""
import sympy as p
from itertools import product

# Eight independent coefficients, including independent endpoint coefficients.
a,b,c,d,e,f,g,k=p.symbols('a b c d e f g k')
vec=p.Matrix([a,b,c,d,e,f,g,k])
invs=p.Matrix([a+b,a-e-g-d-f+c,k-d-f+c])
P=invs.jacobian(vec)
l,u,v,m,x,y=p.symbols('l u v m x y')
orbit=p.Matrix([l+m,-l-m,u+y,u+x,l-x,v+y,m-v,v+x])
Q=orbit.jacobian([l,u,v,m,x,y])
assert P.rank()==3 and Q.rank()==5 and P*Q==p.zeros(3,6)
section=orbit.subs({l:e,u:d,v:k,m:g+k,x:0,y:f-k})
assert (vec-section).applyfunc(p.expand)==p.Matrix([invs[1]-invs[2],
    invs[0]-invs[1]+invs[2],invs[2],0,0,0,0,0]).applyfunc(p.expand)
weight=p.Matrix([[-2,8,-20]])*P
stub=p.Matrix([1,-1,-1,-1,1,-1,1,-1])
assert P*stub==p.zeros(3,1)
print("rank(P), rank(Q), P Q",P.rank(),Q.rank(),P*Q)
print("L response to the eight cells",weight, "stub term",weight*stub)
# Ramond projector from A.5-A.7 for both displacements, all six planes.
def eta(a,bar=False):
    M=p.zeros(4)
    for j,r in product(range(3),repeat=2):
        M[j,r]=p.LeviCivita(a,j,r)
    M[3,a]=(-1 if bar else 1)
    M[a,3]=-M[3,a]
    return M
chi=p.symbols("chi0:6")
h=sum(z*z for z in chi)
U=sum([chi[j]*eta(j) for j in range(3)],p.zeros(4))
V=sum([p.I*chi[j+3]*eta(j,True) for j in range(3)],p.zeros(4))
H=2*p.I*(U+V)
for orientation in (1,-1):
    X0=orientation*(-U+V)/2
    pairing=-p.I*orientation
    neck=X0/pairing
    assert (neck*H.T).applyfunc(p.expand)==h*p.eye(4)
print("opposite BPZ and momentum reversals preserve the same ordered numerator")
# Work in an exterior algebra to avoid commuting the odd entries.
def mul(r,s):
    if r&s: return (0,0)
    swaps=sum((s & ((1<<i)-1)).bit_count() for i in range(4) if r>>i&1)
    return (r|s,(-1)**swaps)
def ext(poly,other):
    out={}
    for r,cr in poly.items():
        for s,cs in other.items():
            z,sign=mul(r,s)
            if sign: out[z]=out.get(z,0)+sign*cr*cs
    return out
T11,T22,T12={3:2},{12:2},{9:1,6:-1}
assert ext(T11,T22)[15]-ext(T12,T12)[15]==6
assert 3*ext(T12,T12)[15]==-6
# Fourier-independent extraction of three subleading terms and stub constant.
t,q,alpha,H0=p.symbols("t q alpha H0",positive=True)
collar=p.exp(-t*H0)*(1+t*H0)/H0**2
for n in range(3):
    assert p.series(p.diff(collar,H0,n),H0,0,1).removeO().expand().coeff(H0,-1-n)==0
z=q/alpha**2/(1+q/(4*alpha**2))**2
rem=p.integrate(p.cancel(p.diff(z,q)/z-1/q),(q,0,1))-p.log(z.subs(q,1))
assert p.simplify(p.expand_log(rem,force=True)-2*p.log(alpha))==0
print("three collar coefficients=0, finite pole remainder=2 log(alpha)")
# Independent null plane waves in the active 4d triplet.
i=p.I
k1=p.Matrix([1,i,0,0])
e1=p.Matrix([0,0,1,-i])
k2=k1.conjugate()
e2=e1.conjugate()
F=lambda k,e:k*e.T-e*k.T
F1,F2=F(k1,e1),F(k2,e2)
assert all(K.dot(K)==E.dot(E)==K.dot(E)==0 for K,E in [(k1,e1),(k2,e2)])
assert F1**2==F2**2==p.zeros(4) and (F1.T*F2).trace()==8
assert all(M[0,1]==-M[2,3] and M[0,2]==M[1,3] and M[0,3]==-M[1,2] for M in [F1,F2])
print("physical active strengths: each null, mixed trace=8")
