"""Exact Wick checks for SEW. Fixed mixed-ground wall, all ordinary DD NS levels."""
from itertools import product
import sympy as s

P,Q,z,w,y,u,v,a,t = s.symbols("P Q z w y u v a t")
p,q,x,d,ell,h = s.symbols("p q x d ell h")
# Ghost sum three at the canonical mixed R pair
assert len([b for b in product(range(2),repeat=4) if 2+sum(b)==3])==4
# Phi sums of the inner marks, outer endpoints and outer PCO.
assert [(chi,pair,pc) for chi in (-2,-3)
        for pair,pcs in [(-2,(0,1,2)),(0,(0,)),(-1,(0,))]
        for pc in pcs if chi+pair+pc==-2]==[(-2,-2,2),(-2,0,0)]

def vand(B,C):
    return ((B-C)*(B-z)*(B-w)*(C-z)*(C-w)*(z-w)
            / ((y-B)*(y-C)*(y-z)*(y-w)))

V = vand(P,Q)
H = (P*s.diff(V,P)+Q*s.diff(V,Q)-2*V
     + Q*s.diff(V,Q).subs(Q,P)-P*s.diff(vand(Q,P),P).subs(P,Q))
assert s.cancel(H*(y-P)**2*(y-Q)**2-(z-w)*(P-Q)**3*(z*w-P*Q))==0
assert s.expand(P*(Q-z)*(Q-w)-Q*(P-z)*(P-w)-(P-Q)*(z*w-P*Q))==0

def f(B):
    return 1/(B-a)-1/(B-w)

D = s.factor(f(v)/(y-w)**2-f(y)/(v-w)**2)
E = (y-z)*(y-u)*(y-w)**4/(y-v)**2
Y = s.factor(-(E*s.diff(D,y)+s.diff(E*D,y))/4)
ct = s.limit(Y,y,s.oo)
assert s.cancel(ct+(w-a)**2*(u+z-2*a)/(4*(v-a)*(v-w)**2))==0
assert s.fraction(Y)[1].free_symbols <= {a,y,v,w}
# Phi + spin powers at z,u,v,w
weights = []
for i,j,k in product((-1,1),repeat=3):
    if i*j*k==-1:
        weights.append(tuple(s.Rational(b,4) for b in
                             (i+j+k-1,i-j-k-1,2-2*i,-4)))
assert sorted(weights)==[(-1,0,1,-1),(0,-1,1,-1),(0,0,0,-1),(0,0,0,-1)]
def spin(B,b):
    return s.prod((B-Z)**power for Z,power in zip((z,u,v,w),b))

S = (v-w)**2/(z-u)/(u-w)
N = (z*w-P*Q)*(P-Q)*(P-v)*(Q-v)/((P-w)**2*(Q-w)**2)*(
    1/(P-z)/(Q-u)+1/(Q-z)/(P-u))*S*ct
R = (z*w-P*Q)*S*sum(
    spin(P,b)/spin(Q,b)*D.subs(y,Q)-spin(Q,b)/spin(P,b)*D.subs(y,P)
    for b in weights)/4

def r(B,C):
    return ((1-d*B)*((1-t*C)/(1-t*B)+(1-x*C)/(1-x*B))
            + 2*(1-d*C))/((1+t*B)*(1+t*C))

n = ((x+t)*(p-q)*(1-d*p)*(1-d*q)/(1+t*p)**2/(1+t*q)**2
     *(1/(1-t*p)/(1-x*q)+1/(1-t*q)/(1-x*p)))
rr = r(p,q)-r(q,p)
def odd(A):
    return A-A.subs(t,-t)

common = -(1+a*(p+q)+t**2*p*q)*t**2/(4*d*(t**2-x**2))
full = common*odd(n-rr)
chart = {P:a+1/p,Q:a+1/q,z:a+t,w:a-t,u:a+x,v:a+d}
# The compact expression holds as a rational identity. For R it is
# enough to compare the first placement and exchange p and q.
rt = (z*w-P*Q)*S*sum(spin(P,b)/spin(Q,b)*D.subs(y,Q) for b in weights)/4
assert s.factor(s.factor(N.subs(chart))/common/n)==1
assert s.factor(s.factor(rt.subs(chart))/common/r(p,q))==1
eps = s.symbols('eps',positive=True)
symmetric = s.factor(full.subs({a:0,q:-p,t:s.I*eps}))
primitive = (s.I*(d**2+eps**2)/(d*eps)*s.atan(x/eps)
             *(s.atan(p*eps)-p*eps/(1+p**2*eps**2)))
assert s.cancel(p*primitive.diff(p,x)-symmetric)==0
print("Symmetric primitive checked exactly against full BPZ contraction")
for q0,expected in [(s.Rational(1,8),s.Rational(9382869603,153736811068750)),
                    (-s.Rational(1,5),s.Rational(136,2090413))]:
    sample = {a:0,p:s.Rational(1,5),q:q0,x:-2,d:1,t:s.I/4}
    for A,B in [(N,n),(R,rr)]:
        assert s.cancel((A.subs(chart)-common*B).subs(sample))==0
    assert s.cancel(full.subs(sample)-s.I*expected)==0
    print("Finite reflected DD strip, q =",q0,":",s.I*expected)

B = odd(n-rr)
for j in (p,q):
    assert s.simplify(B.diff(j).subs({p:0,q:0}))==0
assert B.subs({p:0,q:0})==0
assert s.simplify(B.subs(t,0))==0
assert s.simplify(B.subs(q,p))==0
sp,sq,P0,Q0 = s.symbols('sp sq P0 Q0',positive=True)
rho = s.cancel((sp/ell)*(sq/ell)/(P0/ell-Q0/ell)**2)
assert rho.diff(ell)==0
assert s.simplify((rho**h).diff(h).subs(h,0)-s.log(rho))==0
print("No linear term. Common fixed-map h derivative. OK")
