"""Independent D463 local W^4 contact and auxiliary calibration, not A0."""
from itertools import combinations, product
import sympy as s

# Separated ξ^1 cubic, with last auxiliary at r taken to infinity only after
# its c derivative and eta-xi contraction.  The common CP/BPZ convention is
# that of SWY B.2; x=0,z=1 are the physical W pair.
p,r,a,d,b,t=s.symbols("p r a d b t")
x,z=s.Integer(0),s.Integer(1)
rows=[(x,-1),(z,-1),(r,-2),(d,2)]
phi=s.prod((y-w)**(-n*m) for (y,n),(w,m) in combinations(rows,2))
cs=[x,z,r,t]
bc=s.prod(y-w for y,w in combinations(cs,2))/s.prod(y-b for y in cs)
f=-phi*s.diff(bc,t).subs(t,r)/(r-a)**2
aux=s.factor((2*s.diff(f,a)+s.diff(f,d)+s.diff(f,b)).subs({a:p,d:p,b:p})/(-4*(x-z)))
assert s.factor(aux+(2*p*r-p-r)/(4*(p-r)))==0
a_inf=s.factor(s.limit(aux,r,s.oo))
assert s.factor(a_inf-(2*p-1)/4)==0
orbit=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
assert sum(a_inf.subs(p,v) for v in orbit)==0
assert a_inf.subs(p,0)==-s.Rational(1,4)

# Exact separated quartic vertical endpoint bracket, common -1/4
# PCO contact coefficient factored off. Z is the projective ghost
# polynomial with fourth puncture at infinity, using the ghost vacuum OPE.
X,P,Q=s.symbols("X P Q")
z=s.symbols("z");Z=z*(z-X)*(z-1)
def bracket(p,P,Q,R,x):
    p,P,Q,R,x=map(s.sympify,(p,P,Q,R,x))
    zz=Z.subs(X,x)
    first=(s.diff(zz,z)*(1/(z-P)-1/(z-Q))
           +2*zz*(-1/(z-P)**2+1/(z-Q)**2)).subs(z,p)
    second=s.diff(zz,z).subs(z,Q)*(1/(Q-p)-1/(Q-R))
    return first+second
e,A,B=s.symbols("e A B",nonzero=True)
L=s.factor(s.limit(bracket(A,e*B,0,1,e)/e,e,0))
R=s.factor(s.limit(bracket(1-1/B,1-e/A,1,0,1-e)/e,e,0))
assert s.factor(L-(B*(2/A-1)+1-1/A))==0
assert s.factor(R-((1-2*B)/A+B-1))==0

# Obtain actual PCO attachment orbit from SWY B.1 and exact left
# seam map; do not assume the limiting far/near orbit.
al=s.symbols("alpha",positive=True)
f2=s.Matrix([[1,2*al],[-1,2*al]])
G=f2*s.Matrix([[0,-1],[1,0]])*f2.inv()
T=s.Matrix([[1,-G[0,0]/G[1,0]],[1,0]])
xL=16*al**2/(4*al**2+1)**2
def mob(M,v):
    return s.factor((M[0,0]*v+M[0,1])/(M[1,0]*v+M[1,1]))
Ao=[s.limit(mob(T,v),al,s.oo) for v in orbit]
Bo=[s.limit(mob(T*G,v)/xL,al,s.oo) for v in orbit]
assert Ao==[-1,s.Rational(1,2),2]
assert Bo==[2,-1,s.Rational(1,2)]
assert sum(L.subs({A:aa,B:bb}) for aa,bb in product(Ao,Bo))/9==s.Rational(1,2)
assert sum(R.subs({A:aa,B:bb}) for aa,bb in product(Ao,Bo))/9==-s.Rational(1,2)
mean=s.factor(sum(s.factor(bracket(mob(T,pp),mob(T*G,qq),0,1,xL))
                  for pp,qq in product(orbit,orbit))/(9*xL))
expected=(256*al**10+3840*al**8-2592*al**6+288*al**4+6561*al**2-6561)/(
    2*al**2*(2*al-3)**2*(2*al+3)**2*(4*al**2+9)**2)
assert s.factor(mean-expected)==0
assert s.limit(mean,al,s.oo)==s.Rational(1,2)
assert -s.Rational(1,4)*s.limit(mean,al,s.oo)==-s.Rational(1,8)
# The same exact map depends on q/(4 alpha^2), so at fixed finite
# alpha the fully sewn cutoff q -> 0 gives the same calibration.
q=s.symbols("q",positive=True)
Gq=f2*s.Matrix([[0,-q],[1,0]])*f2.inv()
Tq=s.Matrix([[1,-Gq[0,0]/Gq[1,0]],[1,0]])
xq=16*q*al**2/(4*al**2+q)**2
for v,aa,bb in zip(orbit,Ao,Bo):
    assert s.factor(mob(Tq,v)-mob(T,v).subs(al,al/s.sqrt(q)))==0
    assert s.factor(mob(Tq*Gq,v)-mob(T*G,v).subs(al,al/s.sqrt(q)))==0
    assert s.limit(mob(Tq,v),q,0)==aa
    assert s.limit(mob(Tq*Gq,v)/xq,q,0)==bb
assert s.limit(mean.subs(al,al/s.sqrt(q)),q,0)==s.Rational(1,2)

# SWY B.11 four derivatives of u^2 are twice the two CP contractions.
w1,w2,v1,v2=s.symbols("w1 w2 v1 v2")
w=(w1,w2);v=(v1,v2)
E=s.Matrix([[0,1],[-1,0]])
u=w1*v2-w2*v1
for i,j,k,l in product(range(2),repeat=4):
    assert s.diff(u**2,w[i],v[j],w[k],v[l])==2*(E[i,j]*E[k,l]+E[i,l]*E[k,j])
print("D463 exact auxiliary, both endpoint brackets, nine orbit pairs, finite-alpha rational mean, and all 16 quartic derivative rows pass.")
