#!/usr/bin/env python3
"""D403: local free-field pure auxiliary 4/5-leg diagnostic. No imports
from D390/D402, no claim of a full five-puncture cyclic SFT vertex."""
import sympy as s
import mpmath as mp
R=s.Rational
zero=lambda x: s.factor(s.cancel(x))==0
u,v,z,p,y,b,l,e=s.symbols('u v z p y b l e')
# xi^1(0), xi^1(z), two raised ghost chi(u), chi(v), radius
# antighost at the first xi. Carry the derivative c(z) by splitting.
def c3(a,b,c): return (a-b)*(a-c)*(b-c)
C=s.diff(c3(0,z,z+e),e).subs(e,0)
# eta-xi Wick pairing for order xi'(0),xi'(z),eta(u),eta(v).
E=-1/(u**2*(z-v)**2)+1/(v**2*(z-u)**2)
phi=u**2*v**2*(z-u)**2*(z-v)**2/(z**4*(u-v))
psi=1/(u-v)
K=s.factor(C*E*phi*psi)
assert zero(K+(z*(u+v)-2*u*v)/(z*(u-v)))
assert zero(s.limit(K,z,s.oo)+(u+v)/(u-v))
# Relative orientation of the two radius terms is determined by pulling
# the same chart back by inversion; dx=dlog(u/v) changes sign and K too.
Ki=s.factor(s.limit(K,z,s.oo))
assert zero(Ki.subs({u:1/u,v:1/v},simultaneous=True)+Ki)
# Each raised chi has ghost coefficient -1/4; b_position kills that part.
# The stripping below leaves the common oriented coefficient 1/16.
print('actual two-xi radius kernel (without common 1/16):',K)
print('at infinity:',Ki)

# Independent cubic with (chi 0, chi 1, xi z), using only ghost PCO.
# Wick B(b) from four c operators, incl c'(z).  psi/phi pair
# sign convention matched to SWY (A.22-28) and D402's raw cubic.
cs=[s.S(0),s.S(1),z,z+e]
G=s.diff(sum((-1)**i/(b-c)*c3(*(cs[:i]+cs[i+1:]))
             for i,c in enumerate(cs)),e).subs(e,0)
G=s.factor(G)
assert zero(G-z**2*(z-1)**2/(b*(z-b)**2*(b-1)))
# derivative xi propagator, phi exponential, fixed psi two point
H=G*(-1/(z-y)**2)*(-l**2*(1-l)**2*(z-l)**4/(z**2*(1-z)**2))
# PCO -1/4[2 d_eta+d_b+d_phi] e^2phi eta b
F=s.factor(-R(1,4)*(2*s.diff(H,y)+s.diff(H,b)+s.diff(H,l)).subs({y:p,b:p,l:p}))
assert zero(F+(2*p*z-p-z)/(4*(z-p)))
# derivative in p for independently transported insertion Qxi:
# Qxi=-1/2 c eta; <partial xi(p) eta(z)> = -1/(p-z)^2;
# BC & remaining chi psi/phi at 0,1 give signed factor z(z-1).
dF=s.factor(s.diff(F,p))
# Ordered direct Ward correlator: [dxi(p), c0 e^-phi0 psi0,
# c1 e^-phi1 psi1, cZ etaZ].  All nine fields are odd here:
# group bc,xi/eta,phi,psi including the exponent cocycle.
sectors=[1,0,2,3,0,2,3,0,1]
inversions=sum(a>b for i,a in enumerate(sectors) for b in sectors[i+1:])
ward=(-1)**inversions * c3(0,1,z) * (-1/(p-z)**2) * (-1)*(-1) * (-R(1,2))
assert inversions==14 and zero(ward-dF)
assert zero(dF+z*(z-1)/(2*(p-z)**2))
print('pure cubic F=',F,'; derivative/Qxi pole=',dF)
# Legal cubic orbit average, independent of chart p0.
orb=[p,1/(1-p),(p-1)/p]
F0=s.factor(s.limit(F,z,s.oo))
mean=s.factor(sum(F0.subs(p,k) for k in orb)/3)
a=s.factor(8*(R(1,2)-sum(orb)/3))
assert zero(mean-a/16)
print('legal cyclic mean cubic = a/16, a =',a)
# Same cubic sets a log residue of the xi^2 chi^2 retained exchange.
# Use SWY (2.6) kinetic C*sreg*x_internal²/2, and actual cubic
# -C*a*x_total²*xi/16. Keep only the linear-in-internal source.
sr,Cc,aa,xe,ii,xii,hh=s.symbols('sr Cc aa xe ii xii hh',nonzero=True)
sex=Cc*sr*ii**2/2-Cc*aa*xe*ii*xii/8
ex=s.factor(sex.subs(ii,s.solve(s.diff(sex,ii),ii)[0]))
assert zero(ex+Cc*aa**2*xe**2*xii**2/(128*sr))
# x_external^2=8h; compare with -C*z*h*xi²/4.
z_ex=s.factor(-4*ex.subs(xe**2,8*hh)/(Cc*hh*xii**2))
assert zero(z_ex/2-aa**2/(8*sr))
P=s.Symbol('P')
assert zero((z_ex/2).subs(aa,8*(P-R(1,2)))-2*(2*P-1)**2/sr)
T=s.Symbol('T',positive=True)
assert s.limit((1-s.exp(-sr*T))/sr,sr,0)==T
print('retained log residue in z/2:',s.factor(sr*z_ex/2),
      '= 2(2P-1)^2, in the same legal cubic normalization')

# Two fully position-integrated picture-raised chi currents (u,v).
# Their b_-1 images have only matter branch, coefficient i sqrt(2/alpha')/2;
# multiplying free DD current OPE gives +1/[4(u-v)^2].
J=1/(4*(u-v)**2)
five=F*J
d5=s.factor(s.diff(five,p))
assert zero(d5+z*(z-1)/(8*(z-p)**2*(u-v)**2))
# At a vertical p move there is one b_position, one unintegrated
# picture-raised chi. If the latter is matter branch, phi charge is -4
# (needs -2); ghost branch gives -3. Both ghost branches give -2 but
# b_position annihilates that branch at either moving insertion.
assert -2-2+0+0==-4
assert -2-2+0+1==-3
assert -2-2+1+1==-2
# Therefore this component of five-point PCO pullback is exactly F*J du dv,
# and its compact p deformation is the Qxi term; not a boundary derivative.
print('five-leg local derivative, fixed xi:',d5)
# Reflection in the chart with the two unraised chi at 0,1. Reversing
# the two labels restores the original 0,1 gauge; xi and all additional
# locations map by x->1-x. The exact two-current factor remains even.
refl={p:1-p,z:1-z,u:1-u,v:1-v}
assert zero(F.subs(refl,simultaneous=True)+F)
assert zero(five.subs(refl,simultaneous=True)+five)
assert zero(d5.subs(refl,simultaneous=True)-d5)
assert zero(mean.subs(p,1-p)+mean)
# A reflected deformation moves p by the OPPOSITE amount. Thus the
# paired contact change cancels exactly at finite shift, not only linear.
D=s.Symbol('D')
diff=s.factor(five.subs(p,p+D)-five)
r_diff=s.factor(five.subs({p:1-p-D,z:1-z,u:1-u,v:1-v},simultaneous=True)
                -five.subs(refl,simultaneous=True))
assert zero(diff+r_diff)
print('reflection-paired compact patch and its full cyclic cubic orbit: exactly cancels')

# A smooth compact patch: u in [5/4,3/2], v in [7/4,2], fixed
# legs (0,1,3), p=3+eps.  Bump times (u-v)^2 to permit exact integral.
# C^1 zero extension is enough for these first forms; smooth C-infinity
# replacements have same nonzero sign.  Integral normalized to one.
lo,hi,lv,hv=map(R,['5/4','3/2','7/4','2'])
U=(u-lo)**2*(hi-u)**2*30/(hi-lo)**5
V=(v-lv)**2*(hv-v)**2*30/(hv-lv)**5
assert s.integrate(U,(u,lo,hi))==1
assert s.integrate(V,(v,lv,hv))==1
bump=(u-v)**2*U*V
eps=s.Symbol('eps',positive=True)
patch=s.integrate(s.integrate(s.factor(d5.subs({z:3,p:3+eps})*bump),(u,lo,hi)),(v,lv,hv))
assert zero(patch+3/(4*eps**2))
print('compact infinitesimal face exact, normalized bump:',patch)
# Finite deformation p -> p+delta*bump, p kept away from punctures.
# Nonzero exact sign and independent quadrature convergence to derivative.
mp.mp.dps=35
for ee in [mp.mpf('.5'),mp.mpf('.25')]:
    ff=s.lambdify((u,v),bump,'mpmath')
    f0=s.lambdify((u,v,p),five.subs(z,3),'mpmath')
    # F(p+d)-F(p) = -(3/4)*d/[(p-3)(p+d-3)]/(u-v)^2
    # use cancellation-free quotient, compare direct point difference.
    last=None
    for delta in [mp.mpf('1e-5'),mp.mpf('1e-7')]:
        fun=lambda uu,vv: -mp.mpf(3)/4*ff(uu,vv)/((uu-vv)**2*ee*(ee+delta*ff(uu,vv)))
        a0=mp.mpf(5)/4; a1=mp.mpf(3)/2; b0=mp.mpf(7)/4; b1=mp.mpf(2)
        integ=mp.quad(lambda uu:mp.quad(lambda vv:fun(uu,vv),[b0,b1]),[a0,a1])
        assert integ < 0
        uu=(a0+a1)/2; vv=(b0+b1)/2
        brute=(f0(uu,vv,3+ee+delta*ff(uu,vv))-f0(uu,vv,3+ee))/delta
        assert abs(brute-fun(uu,vv))<mp.mpf('1e-25')
        err=abs(integ+3/(4*ee**2))
        if last: assert err<last/90
        last=err
    print('finite contact derivative at eps',ee,mp.nstr(integ,18),'target',-3/(4*ee**2))
# Cyclic sum cannot remove the isolated p=3 double pole: for Qxi at
# other legs, the vertical ∂xi(p) can contract with eta only at the Qxi
# leg or at the attached-picture slots u/v (also if X0 acts on Qxi).
# They cannot lie at 3, which has an ordinary unraised chi in those terms.
other=[0,1,u,v]
for q in other:
    assert zero(s.limit((p-3)**2/(p-q)**2,p,3))
# The same proof holds with higher eta derivatives in the attached PCO
# images: their poles remain at u or v, not at 3.
# Matter direction covariance: one arbitrary unit direction projects
# each of four chi fields. Both current & fermion pair give n², hence
# the local defect is proportional to (n²)^2, not an antisymmetric tensor.
n=s.Matrix(s.symbols('n0:3')); O=s.Matrix([[R(3,5),-R(4,5),0],
                                             [R(4,5),R(3,5),0],[0,0,1]])
assert s.expand((O*n).dot(O*n)-n.dot(n))==0
# A compatible nonlinear auxiliary field coordinate *can* compensate a
# five-vertex change; this is not used to compute the vertex. From the
# actual stationary action B=2t2-zA, a compact delta t2 leaves z,t1 fixed.
h,xi,eta,t1,t2,zz,g,m1,m2,j,j1,vc,A,B=s.symbols('h xi eta t1 t2 zz g m1 m2 j j1 vc A B')
pure=-(1+zz*h)*xi**2/4+(t1*h+t2*h*h)*xi
u0=s.series(s.solve(s.diff(pure,xi),xi)[0],h,0,3).removeO()
assert zero(u0-(2*t1*h+(2*t2-2*zz*t1)*h*h))
# Under xi=eta+g h², t2'=t2-g/2, eta0=B-g.
pure2=s.series(pure.subs(xi,eta+g*h*h),h,0,3).removeO()
assert zero(pure2.coeff(h,2).coeff(eta,1)-(t2-g/2))
mixed=m1*h+m2*h*h+(j+j1*h)*xi+vc*xi**2
new=s.series(mixed.subs(xi,eta+g*h*h),h,0,3).removeO()
assert zero(new.subs(eta,0).coeff(h,2)-(m2+j*g))
assert zero((m2+j*g)+j*(B-g)+A*j1+A*A*vc-(m2+j*B+A*j1+A*A*vc))
print('nonlinear chart companion: delta B=-g, delta m2=+Jg; stationary sum invariant if complete.')
print('PASS; a compact pure five-point contact is an independent unresolved input.')
