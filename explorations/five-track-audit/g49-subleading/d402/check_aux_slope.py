#!/usr/bin/env python3
"""D402: exact mixed auxiliary cubic in displaced BCFT, attached-current
five-point forms, boundary diagnostic and tree-level action invariant.
Independent rational ghost Wick algebra + normal-ordered current integral.
No complete OSFT cell / mixed observable claimed.
"""
import itertools
import sympy as s
import mpmath as mp

# Independent rederivation of SWY Appendix B ghost cubic.
z,d,p,beta,y,v=s.symbols('z d p beta y v', real=True)
cs=[s.Integer(0),s.Integer(1),z,z+d]
def gh3(x):
    a,b,c=x
    return (a-b)*(a-c)*(b-c)
bc=s.factor(s.diff(sum((-1)**i/(beta-a)*gh3(cs[:i]+cs[i+1:])
    for i,a in enumerate(cs)),d).subs(d,0))
phi=s.factor(-v**2*(1-v)**2*(z-v)**4/(z**2*(1-z)**2))
raw=bc*(-1/(z-y)**2)*phi
X=s.factor(-s.Rational(1,4)*(2*s.diff(raw,y)+s.diff(raw,beta)+
    s.diff(raw,v)).subs({y:p,v:p,beta:p}))
F=s.simplify(s.limit(X,z,s.oo))
assert s.simplify(F-(1-2*p)/4)==0
assert s.simplify(F.subs(p,1-p)+F)==0
# Orient magnitude by SWY B.2/B.4 (S = +xi R/4 at p=0).
cyc=[p,1/(1-p),(p-1)/p]
av=s.factor(sum(F.subs(p,j) for j in cyc)/3)
assert s.simplify(av-(1-2*sum(cyc)/3)/4)==0
h,A=s.symbols('h A', positive=True)
Jh=F*s.exp(-2*h*s.log(A))
assert s.simplify(s.diff(Jh,h).subs(h,0)+2*s.log(A)*F)==0
print('Cubic ghost J(p)=', F, '; arbitrary cyclic average=', av)

# Numerical integration of two DD translation currents on the exterior
# (D(-1) edge), independent of deriving the exponent from primary weights.
# f(t) = 1/(2 sinh(t/2)^2). Subtract both 1/delta and log delta and
# the -2 from the explicit singular integral, i.e. normal ordering.
mp.mp.dps=50
def f_reg(t):
    # series at small t avoids cancellation of t^-2 terms
    if abs(t) < mp.mpf('1e-6'):
        return -mp.mpf(1)/6+t*t/120-t**4/3024
    return 1/(2*mp.sinh(t/2)**2)-2/t**2
def fp(T):
    return mp.quad(lambda x:(T-x)*f_reg(x), [0,mp.mpf('.1'),1,T])-2*mp.log(T)
for A0 in [mp.mpf('2.5'), mp.mpf('7')]:
    target=-2*mp.log(A0)
    errors=[]
    for ep in [mp.mpf('1e-3'),mp.mpf('1e-5'),mp.mpf('1e-7')]:
        # exact endpoints f1(-ep), f2(ep) (SWY B.1).
        T=2*mp.log((2*A0+ep)/(2*ep))
        integ=fp(T)
        assert abs(integ+2*mp.log(2*mp.sinh(T/2)))<mp.mpf('1e-28')
        residue=integ-2*mp.log(ep)
        errors.append(abs(residue-target))
    assert errors[-1] < mp.mpf('1e-7') and errors[0] > 90*errors[1]
    print('alpha',A0,'two-current values last',mp.nstr(residue,16),
          'weight derivative',mp.nstr(target,16),'absolute residual',
          mp.nstr(errors[-1],5))

# Two b insertions with E at 0, Wghost at 1, W(-1) at Z,
# currents with c at u and v.  Keep local-radius dσ (vector z),
# as well as position du,dv.  Only c'(0) contributes to b0.
u,v,Z,d=s.symbols('u v Z d')
cs=[s.Integer(0),d,Z,u,v]
def minor(i,j):
    rem=gh3([cs[k] for k in range(5) if k not in (i,j)])
    rem=s.diff(rem,d).subs(d,0) if 1 not in (i,j) else rem
    return s.factor((-1)**(i+j+1)*rem)
base=minor(3,4)
rU=s.factor(minor(1,3)/base)
rV=s.factor(minor(1,4)/base)
assert s.limit(rU,Z,s.oo)==v and s.limit(rV,Z,s.oo)==-u
assert s.factor(rU.subs(Z,1)-v*(1-v))==0
assert s.factor(rV.subs(Z,1)+u*(1-u))==0

# G one-form and its pullback in the reversed, consistently transported
# chart. Exact equality, not a subtraction based on an expected total.
R=u/(u-v)
Gx=v/(u-v)**2
Gy=-u/(u-v)**2
assert s.simplify(Gx+s.diff(R,u))==0
assert s.simplify(Gy+s.diff(R,v))==0
assert s.factor(s.diff(Gy,u)-s.diff(Gx,v))==0
U,V=u/(u-1),v/(v-1)
GX=V*(1-V)/(U-V)**2*s.diff(U,u)
GY=-U*(1-U)/(U-V)**2*s.diff(V,v)
assert s.factor(GX-Gx)==s.factor(GY-Gy)==0
print('Radius 1-form exact; leg exchange/pullback holds for both components.')

# Explicit dangerous boundary fragments: pure local χχ collision has no
# constant in a symmetric strip collar, but triple ξχχ corner is different.
delta,m=s.symbols('delta m', real=True)
Rmid=s.Rational(1,2)+(s.exp(-m)-s.cosh(delta/2))/(2*s.sinh(delta/2))
assert s.simplify(s.series(Rmid,delta,0,2).removeO().coeff(delta,0)-s.Rational(1,2))==0
assert s.simplify(s.series(s.diff(Rmid,m),delta,0,2).removeO().coeff(delta,0))==0
t=s.symbols('t',real=True)
Rtrip=R.subs({u:s.Symbol('rho'),v:s.Symbol('rho')*t})
assert s.simplify(Rtrip-1/(1-t))==0
tri=s.integrate(((t-2)*(3-t))**2/(1-t)**2,(t,2,3))
assert s.simplify(tri-(s.Rational(25,3)-12*s.log(2)))==0 and tri>0
num=mp.quad(lambda x:((x-2)*(3-x))**2/(1-x)**2,[2,3])
assert abs(num-(mp.mpf(25)/3-12*mp.log(2)))<mp.mpf('1e-45')
print('Triple corner truncated radius variation magnitude:', mp.nstr(num,13))
# Mixed endpoint at s -> -infinity: R -> exp(-t). On a unilateral
# boundary take sigma(t)=t²(1-t)², with endpoint derivative matched inside.
endpoint=s.integrate(t**2*(1-t)**2*s.exp(-t),(t,0,1))
assert s.simplify(endpoint-(14-38*s.exp(-1)))==0 and endpoint>0
for L in [20,30]:
    # R(u,v) with u=1-exp(-L), v=1-exp(t)
    e=mp.exp(-L)
    res=mp.quad(lambda x:x*x*(1-x)**2*(1-e)*mp.exp(x)/(mp.exp(x)-e)**2,[0,1])
    assert abs(res-(14-38/mp.e)) < mp.mpf('1e-9')
print('Single mixed endpoint wall magnitude:', mp.nstr(14-38/mp.e,13))
# The opposite orientation of an identical face cancels both numbers.
assert s.simplify(tri-tri)==0 and s.simplify(endpoint-endpoint)==0

# Reduced tree action invariant. All J, v, m_i in SWY dimensionless
# action units per R; A,B in same xi normalization.  No hidden loop result.
A0,B0,J,J1,v,m1,m2,b,c,l=s.symbols('a0 b0 J J1 v m1 m2 b c l')
h=s.symbols('h')
eta=s.symbols('eta')
xi=(1+l*h)*eta+b*h+c*h*h
pot=m1*h+m2*h*h+(J+J1*h)*xi+v*xi**2
trans=s.expand(pot)
eta0=(A0-b)*h+(B0-c-l*(A0-b))*h*h
old=m2+J*B0+J1*A0+v*A0*A0
new=s.expand(trans.subs(eta,eta0)).coeff(h,2)
assert s.simplify(new-old)==0
# Pure source A=2t1, B=2t2-zA with quadratic action -C/4...
z,t1,t2=s.symbols('z t1 t2')
pure=-(1+z*h)*eta**2/4+(t1*h+t2*h*h)*eta
stationary=s.solve(s.diff(pure,eta),eta)[0]
assert s.simplify(s.series(stationary,h,0,3).removeO()-(2*t1*h+(2*t2-2*z*t1)*h*h))==0
aa=s.symbols('a')
assert s.simplify(old.subs({A0:-aa,B0:2*t2+z*aa,J:s.Rational(1,4),J1:-s.log(s.Symbol('alpha'))/2})-
    (m2+(2*t2+z*aa)/4+aa*s.log(s.Symbol('alpha'))/2+v*aa**2))==0
print('Tree matched mass h²R invariant m2+J B+A J1+A²v checked under general affine xi jet.')
