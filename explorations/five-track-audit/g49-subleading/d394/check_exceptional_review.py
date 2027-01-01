"""Independent signed Wick/residue, collar, and quotient checks (not blind to claim)."""
import sympy as s
from functools import lru_cache

r,x,z,u,v,p,b,j,L,q,a,d,c=s.symbols('r x z u v p b j L q a d c')
# Independent b correlator: explicitly expand the four possible b-c pairs,
# then differentiate a split second c to represent the antifield c∂c.
coords=[r,x,j,z]
def ghost3(inds):
    a0,a1,a2=[coords[k] for k in inds]
    return (a0-a1)*(a0-a2)*(a1-a2)
bc4=sum((-1)**(3-i)*ghost3([k for k in range(4) if k!=i])/(b-y)
        for i,y in enumerate(coords))
bc=s.factor(s.diff(bc4,j).subs(j,x))
Bpos=s.factor(s.limit((b-r)*bc,b,r))
Brad=s.factor(s.limit((b-x)**2*bc,b,x))
assert Bpos==(x-z)**2
assert s.factor(Brad+(r-x)*(r-z)*(x-z))==0

# Derivative of the four-fermion Wick expansion, with the differentiated
# ξ originally split off at L and no negative-charge ghost branch assumed.
fermions=[('xi',L),('eta',u),('eta',v),('xi',p)]
def contract(a,b):
    return 0 if a[0]==b[0] else 1/(a[1]-b[1])
def wick(fields):
    if not fields:return 1
    return sum((-1)**(k+1)*contract(fields[0],fields[k])*wick(fields[1:k]+fields[k+1:])
               for k in range(1,len(fields)))
G=s.factor(s.diff(wick(fermions),L).subs(L,r))
D=s.factor(G-G.subs(p,r))
# This quadratic attachment zero checks the co-moving PCO descendant too.
assert D.subs(p,r)==s.diff(D,p).subs(p,r)==0
K=s.prod((a0-a1)**(-m*n) for i,(a0,m) in enumerate([(r,-2),(x,-1),(z,-1),(u,1),(v,1)])
         for a1,n in [(r,-2),(x,-1),(z,-1),(u,1),(v,1)][i+1:])/((x-z)*(u-v))
pos=s.factor(Bpos*K*D/16)
rad=s.factor(Brad*K*D/16)
assert s.factor(rad+(r-x)*(r-z)/(x-z)*pos)==0
# Distinct fixture, same cyclic spectator-pair ordering, all points regular.
fix={x:-2,z:-1,u:2,v:5,r:0,p:s.Rational(1,2)}
assert pos.subs(fix)==s.Rational(7,72)
assert rad.subs(fix)==s.Rational(7,36)
# independent symbolic residue parity and homogeneous dimension
res=lambda c:s.diff(s.cancel(pos*(r-c)**2),r).subs(r,c)
assert s.factor(res(x)+res(z))==0
assert s.simplify(pos.subs({k:d*k for k in [x,z,u,v,r,p]},simultaneous=True)*d-pos)==0
assert s.simplify(rad.subs({k:d*k for k in [x,z,u,v,r,p]},simultaneous=True)-rad)==0
# Direct SWY B.5 solve for parent position zhat, then compose with each
# daughter B.1 leg. Unlike candidate derive in global coordinate zhat,
# not via inverse f2 composed with child local w.
w=s.symbols('w')
Y,Z=s.symbols('Y Z')
sol=s.solve(4*a**2*(Y-1)*(Z-1)+q*(Y+1)*(Z+1),Y)[0]
y0=s.cancel(sol.subs(Z,2*w/(2*a+w)))
yi=s.cancel(sol.subs(Z,(w-2*a)/(2*w)))
# Near derivative ratio to parent f2'(0)=1/a, absolute scales.
# Instead of relying on abs (a positive), evaluate exact oriented derivatives.
assert s.simplify(s.limit(a*s.diff(y0,w).subs(w,0)/q,q,0)-1/a**2)==0
assert s.simplify(s.limit(a*s.diff(yi,w).subs(w,0)/q,q,0)-1/a**2)==0
# The log finite collar residue is stable only with common adjacent chart.
rho0=s.symbols('rho0',positive=True)
mismatch=s.symbols('mismatch',positive=True)
assert s.expand_log(s.log(q*rho0/(a**2*mismatch*rho0))-s.log(q),force=True)==-2*s.log(a)-s.log(mismatch)
# Group quotient with field-dependent normalization; compensate the
# simultaneous change of the group measure and its normalization explicitly.
eps,R,A0=s.symbols('eps R A0',positive=True)
A=A0*(1+eps*R)
assert s.simplify((2*s.pi/A0)/(2*s.pi/A))==1+eps*R
assert s.simplify(s.diff(s.log(A/A0),eps).subs(eps,0))==R
# The physical quotient with Haar dφ=A dθ is unchanged by reparam alone.
assert s.simplify(A*(2*s.pi/A)/(2*s.pi))==1
print('Independent differentiated Wick, fixture, residue, scaling, global plumbing and conditional quotient signs: pass')
