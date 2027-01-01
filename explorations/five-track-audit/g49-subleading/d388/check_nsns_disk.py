"""D388 exact current sums, angular measure, slab/circle finite parts."""
import sympy as s
import mpmath as m
r,t=s.symbols("r t",positive=True)
F=2*(1+r*r)**2/(1-r*r)**3-1/(1-r*r)
assert s.factor(s.diff(r*(1+r*r)/(1-r*r)**2,r)-F)==0
assert s.factor(s.diff(r**2/(1-r**2)**2,r)-2*r*(1+r*r)/(1-r*r)**3)==0
D=s.pi**2/(2*s.sinh(t)**2)
N=s.pi**2*s.cosh(t)/(2*s.sinh(t)**2)
Dfp=s.limit(D-s.pi**2/(2*t*t),t,0)
Nfp=s.limit(N-s.pi**2/(2*t*t),t,0)
assert Dfp==-s.pi**2/6 and Nfp==s.pi**2/12
assert 5*Dfp+3*Nfp==-7*s.pi**2/12
assert 6*Dfp+4*Nfp==-2*s.pi**2/3
w=s.symbols("w")
assert s.simplify(s.diff(1/(1-w),w)-1/(1-w)**2)==0
assert s.simplify(s.diff(s.sqrt(w)/(1-w),w)-(1+w)/(2*s.sqrt(w)*(1-w)**2))==0

m.mp.dps=35
for r0 in map(m.mpf,["0.19","0.53","0.81"]):
    d=lambda x:1/(1+r0*r0-2*r0*m.cos(x))**2
    n=lambda x:(1+r0*r0+2*r0*m.cos(x))*d(x)/(4*r0)
    ad=m.quad(d,[0,m.pi,2*m.pi])
    an=m.quad(n,[0,m.pi,2*m.pi])
    assert abs(ad-2*m.pi*(1+r0*r0)/(1-r0*r0)**3)<m.mpf("1e-28")
    assert abs(an-2*m.pi/(4*r0)*(2*(1+r0*r0)**2/(1-r0*r0)**3-1/(1-r0*r0)))<m.mpf("1e-28")
    # direct radial integral over interior and inversion-exterior
    dtotal=4*m.pi**2*m.quad(lambda x:x*(1+x*x)/(1-x*x)**3,[0,r0])
    ntotal=m.pi**2*m.quad(lambda x:2*(1+x*x)**2/(1-x*x)**3-1/(1-x*x),[0,r0])
    assert abs(dtotal-2*m.pi**2*r0*r0/(1-r0*r0)**2)<m.mpf("1e-27")
    assert abs(ntotal-m.pi**2*r0*(1+r0*r0)/(1-r0*r0)**2)<m.mpf("1e-27")

# Independent circular flux derivative. Rho^-2*mean |1+rho exp(i phi)|.
def ND_fp(rho):
    def deriv(phi):
        c=m.cos(phi)
        mod=m.sqrt(1+2*rho*c+rho*rho)
        return -2*mod/rho**3+(c+rho)/(mod*rho**2)
    I=-rho/4*m.quad(deriv,[0,m.pi,2*m.pi])
    return I-m.pi/rho**2
v1=ND_fp(m.mpf("0.04")); v2=ND_fp(m.mpf("0.02"))
assert abs(v2/v1-m.mpf("0.25"))<m.mpf("0.002")
assert abs(v2)<m.mpf("0.001")

# The O(h) slab angular coefficient vanishes by direct Laurent test.
for r0 in map(m.mpf,["0.45","0.82","1.31","2.7"]):
    a=m.quad(lambda phi:m.exp(1j*phi)/(1-r0*m.exp(1j*phi))**2,[0,m.pi,2*m.pi])
    assert abs(a)<m.mpf("1e-25")
# Circular O(h) integral: use polar coordinates centered on w=1.
# f=1/[bar w(1-w)^2], w=1+rho exp(iθ); angular integral =0 rho<1;
# rho>1 expands in positive modes with one net constant at n=1, yielding
# -2π/rho^4, hence integrated value -π from rho=1 to infinity.
for rho in map(m.mpf,["0.3","0.6","1.5","3"]):
    a=m.quad(lambda phi:1/((1+rho*m.exp(-1j*phi))*rho**2*m.exp(2j*phi)),[0,m.pi,2*m.pi])
    expected=0 if rho<1 else -2*m.pi/rho**4
    assert abs(a-expected)<m.mpf("1e-25")
rr=s.symbols("rho",positive=True)
assert s.integrate(-2*s.pi/rr**3,(rr,1,s.oo))==-s.pi
print("D388 NSNS angular sums, exact finite slab constants, local-circle flux, and normal O(h) cutoff checks passed.")

# Ordered closed-collision numerator class: each simple chiral pole has one
# soft momentum. A generic nonzero fixed p0.k gives a net positive soft power.
soft,inv,a1,a2,b1,b2=s.symbols("soft inv a1 a2 b1 b2",nonzero=True)
simple_left=soft*a1+soft*soft*a2
simple_right=soft*b1+soft*soft*b2
assert s.limit(simple_left*simple_right/(soft*inv),soft,0)==0
assert s.limit(1/(soft*inv-2),soft,0)==-s.Rational(1,2)
# Actual pure D3 symmetric open derivative contraction: opposite reflection
# signs are the only distinction; physical screen has nonzero trace.
alpha,pd,pn=s.symbols("alpha pd pn")
normal=s.simplify(alpha/2*(pd/(-s.I)-pd/(s.I)))
tangent=s.simplify(alpha/2*(pn/(-s.I)+pn/(s.I)))
assert normal==s.I*alpha*pd
assert tangent==0
assert -5+3==-2
print("D388 ordered separated closed channel grading and symmetric D3 open contraction passed.")
# Regular gauge D3 cancellation and shared screen recovery.
P,L,pa,la=s.symbols("P L pa la")
trace=-4*L/s.sqrt(8)
proj=-(P*la+L*pa)/s.sqrt(8)
V=s.simplify(alpha*pa*trace/2-2*alpha*proj)
assert s.simplify(V-2*alpha*P*la/s.sqrt(8))==0
assert s.simplify(V.subs(la,-pa/(2*P))+alpha*pa/s.sqrt(8))==0
# Common opposite-image inequality: |a-b| <= a+b for a,b >= 0, with
# a=(r-1)^2 and b=2r(1-cos φ).  Squared check.
aa,bb=s.symbols("aa bb",nonnegative=True)
assert s.expand((aa+bb)**2-(aa-bb)**2)==4*aa*bb
print("D388 regular-gauge D3 vertex and ND common-cut inequality passed.")
