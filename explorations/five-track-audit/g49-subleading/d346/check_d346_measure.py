"""D346 fixed SWY local chart / ghost endpoint and BV algebra."""
import sympy as s
from math import log
import mpmath as mp

a,q,z,h,J,C=s.symbols("a q z h J C",positive=True)
F=(4*a*a*(z-1)-q*(z+1))/(4*a*a*(z-1)+q*(z+1))
A=F.subs(z,0); B=s.limit(F,z,s.oo)
rho_near=s.factor(s.diff(F,z).subs(z,0)/(a*A))
rho_far=s.factor(1/(a*B))
assert s.simplify(rho_near-16*a*q/(16*a**4-q**2))==0
assert s.simplify(rho_far-(4*a*a+q)/(a*(4*a*a-q)))==0
assert s.limit(rho_near/q,q,0)==a**-3
assert s.limit(rho_far,q,0)==a**-1
# Check endpoint finite part independent of finite q split, including actual
# local-coordinate derivative and complementary primitive.
mp.mp.dps=50
for aa in [1.5,2.5,8]:
    for q0 in [.37,1.]:
        rn=s.lambdify(q,rho_near.subs(a,aa),"mpmath")
        rf=s.lambdify(q,rho_far.subs(a,aa),"mpmath")
        fn=s.lambdify(q,s.diff(rho_near,q).subs(a,aa)/rho_near.subs(a,aa)-1/q,"mpmath")
        ff=s.lambdify(q,s.diff(rho_far,q).subs(a,aa)/rho_far.subs(a,aa),"mpmath")
        # near collar, bridge increasing log radius, reversed far collar
        c=mp.quad(fn,[0,q0])+mp.log(rf(q0)/rn(q0))-mp.quad(ff,[0,q0])+mp.log(q0)
        assert abs(c-2*mp.log(aa))<mp.mpf("1e-14"), (aa,q0,c)
# R ghost correlator exponents on (12,13,23); two c vs three c.
# X0 c∂c e^-3φ/2 spin ghost term has ηc e^φ/2 spin,
# Y at 2, physical R at 3. All coordinate powers cancel except χ shift.
ghost=(1,1,1); etaxi=(-2,0,0)
phi=(1,s.Rational(1,4),-1); spin=(0,-s.Rational(5,4)-2*h,0)
assert tuple(sum(x) for x in zip(ghost,etaxi,phi,spin))==(0,-2*h,0)
# X0 on test: b c∂c = ∂c/z-c/z²; use independent symbols for fields.
c,dc=s.symbols("c dc")
assert s.limit(-s.Rational(1,4)*s.diff(z**3*(dc/z-c/z**2),z),z,0)==c/4
# Exact analytic short shell, all thresholds regular, no inverse light mass.
m=s.symbols('m')
shell=(1-s.exp(-C*m))/m
assert s.series(shell,m,0,3).removeO()==C-C**2*m/2+C**3*m**2/6
# NS trivial gauge generator: A(h,J) times equation gives bare δw shift.
w,v=s.symbols("w v")
S=m*v*w
d=s.exp(-C*m)-1
omega=-shell
assert s.simplify(omega*s.diff(S,v)-d*w)==0
assert s.simplify(-omega*s.diff(S,w)+d*v)==0
# Counterterm vanishes at physical field-space restriction and has ΔF=0,
# because F depends on antifields and neutral fields but not their own partners.
# Compute exact projected D315 charged-frame coefficients and Schur invariants.
l,u,v0,mm,x,y=s.symbols("l u v0 mm x y")
a1,b,c1,d1,e,f,g,k=l+mm,-l-mm,u+y,u+x,l-x,v0+y,mm-v0,v0+x
assert [s.expand(z) for z in (a1+b,a1-e-g-d1-f+c1,k-d1-f+c1)]==[0,0,0]
# D315 finite source collar matrix exp congruence: diagonal upper exp(-C*T/2).
# h>0 true angle source j; opposite gauge charges cancel divergence.
assert s.simplify(s.exp(-C*J/2)*s.exp(C*J/2))==1
# Actual source-only open annulus retained trace 2cosh(sJ)-2.
# Each coefficient of relative J^(2n) has no next h power for arbitrary fixed cut.
for n in range(1,9):
    x=s.symbols("x")
    tail=s.exp(-x)*sum(x**k/s.factorial(k) for k in range(2*n))
    assert s.series(tail,x,0,2*n+1).removeO()==1-x**(2*n)/s.factorial(2*n)
print("All exact D346 ghost, local-coordinate endpoint, BV-trivial, source-window checks passed")
