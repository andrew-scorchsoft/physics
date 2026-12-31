"""D383 exact algebra and finite RR profile checks (not full BCFT)."""
import sympy as s
import mpmath as mp

x,y,M,k,b,B=s.symbols("x y M k b B",positive=True)
F=s.Function("F")(x,y)
A=lambda f:y*s.diff(f,x)
D=lambda f:y*s.diff(f,y)
V=lambda f:A(f)-s.I*D(f)
U=lambda f:A(f)+s.I*D(f)
delta=lambda f:y**2*(s.diff(f,x,2)+s.diff(f,y,2))
assert s.simplify(D(A(F))-A(D(F))-A(F))==0
assert s.simplify(U(V(F))-s.I*V(F)-delta(F))==0
Q=s.exp(2*s.pi*s.I*k*x-2*s.pi*k*y)
assert s.simplify(delta(Q*y**(-s.Rational(1,2)))/Q-2*s.pi*k*s.sqrt(y)-s.Rational(3,4)/s.sqrt(y))==0
d=s.Function("d")(y)
Dh=lambda f:D(f)+d*f
Vh=lambda f:A(f)-s.I*Dh(f)
Uh=lambda f:A(f)+s.I*Dh(f)
assert s.simplify(Uh(Vh(F))-s.I*Vh(F)-delta(F)-2*d*D(F)-(D(d)+d*d-d)*F)==0
H=1+B/s.sqrt(y)
df=-D(s.log(H))
defect=2*df*D(Q*H)+(D(df)+df**2-df)*Q*H
assert s.simplify(s.limit(defect/Q/s.sqrt(y),y,s.oo)+2*s.pi*k*B)==0

# Coupling exponent and fixed-M four-open disk/annulus scaling
chi,no,nc=s.symbols("chi no nc",integer=True)
w=lambda c,o,z:-c+s.Rational(1,2)*o+z
assert w(chi-1,no-2,nc)==w(chi,no,nc)
assert w(chi-2,no,nc-2)==w(chi,no,nc)
gp=1/y
ap=s.sqrt(y)/M**2
assert s.simplify(gp*ap**4-y/M**8)==0
assert s.simplify(gp**2*ap**4-1/M**8)==0
h=s.Function("h")(y)
L=s.Function("L")(y)
short=(1-s.exp(-L*h))/h
long=s.exp(-L*h)/h
assert s.simplify(s.diff(short,y)+s.diff(long,y)+s.diff(h,y)/h**2)==0
assert s.simplify(s.diff(short,y,2)+s.diff(long,y,2)-
    2*s.diff(h,y)**2/h**3+s.diff(h,y,2)/h**2)==0

# T-dual D0 action and WZ normalization
a,R,g=s.symbols("a R g",positive=True)
RA=a/R
gA=g*s.sqrt(a)/R
assert s.simplify(2*s.pi*RA/(gA*s.sqrt(a))-2*s.pi/g)==0
mu=lambda p:1/((2*s.pi)**p*a**((p+1)/2))
assert s.simplify(mu(4)/mu(0)*(2*s.pi*a)**2/2-s.Rational(1,8)/s.pi**2)==0

# Dimensionless Chern density normalization and exterior line second moment
r,ell,u=s.symbols("r ell u",positive=True)
density=ell**4/(s.pi**2*r**2*(r**2+ell**2)**3)
sphere=2*s.pi**2*r**3
assert s.simplify(s.integrate(sphere*density,(r,0,s.oo))-s.Rational(1,2))==0
assert s.simplify(s.integrate(sphere*density*r**2,(r,0,s.oo))-ell**2/2)==0

mp.mp.dps=45
half=mp.mpf("0.5")
def core(z):
    return (mp.exp(-z)-z*mp.expint(1,z))/2
def line_mix(k):
    def integrand(xi):
        v=k*k/(4*xi)
        return xi*mp.exp(-xi)*(-mp.expm1(-v))/v/2
    return mp.quad(integrand,[0,mp.mpf(".01"),1,mp.inf])
def line_closed(k):
    return 4/k**2-4*mp.besselk(1,k)/k-2*mp.besselk(0,k)-k*mp.besselk(1,k)/2
for z in map(mp.mpf,[".0001",".01",".2",".99"]):
    numerical=mp.quad(lambda t: mp.exp(-z/t)/2,[0,z,1])
    assert abs(core(z)-numerical)<mp.mpf("1e-38")
    assert 0<=half-core(z)<=z*(1+mp.log(1/z))/2
    # log u changes z by exp(-2 log u)
    for j in (1,2):
        assert abs(mp.diff(lambda v:core(z*mp.exp(-2*v)),0,j)) <= 4*z*(1+mp.log(1/z))
for k0 in map(mp.mpf,[".001",".02",".3","1","2","5","15"]):
    lm=line_mix(k0); lc=line_closed(k0)
    assert abs(lm-lc)<mp.mpf("1e-36"),(k0,lm,lc)
    assert 0<=half-lm<=k0*k0/16
    assert abs(mp.diff(lambda v:line_closed(k0*mp.exp(v)),0)) <= k0*k0/8
    assert abs(mp.diff(lambda v:line_closed(k0*mp.exp(v)),0,2)) <= (1+1/mp.e)*k0*k0/4
assert abs((half-line_closed(mp.mpf(".00001")))/mp.mpf(".00001")**2-mp.mpf(1)/16)<mp.mpf("1e-10")
assert line_closed(mp.mpf(100))<mp.mpf("0.001")
# Saturated SWY moment ratio, independent direct numerical integration.
a0=mp.mpf(".07")
for n in range(4):
    p=4+2*n
    norm=mp.quad(lambda R:R**(p-2)*mp.exp(-a0*R*R),[0,1,mp.inf])
    for m in (1,2):
        val=mp.quad(lambda R:R**(p-2+m)*mp.exp(-a0*R*R),[0,1,mp.inf])/norm
        exact=a0**(-mp.mpf(m)/2)*mp.gamma(mp.mpf(p-1+m)/2)/mp.gamma(mp.mpf(p-1)/2)
        assert abs(val-exact)<mp.mpf("1e-38")
# Uniform half-order transverse moment test: m-r=2j-1.
# Direct integration after transforming Z=hR verifies factorisation; all
# allowed j,r have p-1+m-r-s >= p-2-s.
for n in (0,2):
    p=4+2*n
    for j,r in ((0,0),(0,2),(1,0),(1,3),(2,4)):
        m=2*j+r-1
        for extra in (mp.mpf("0.5"),mp.mpf(1)):
            power=p-2+m-r-extra
            assert power>-1
            direct=mp.quad(lambda R:R**power*mp.exp(-a0*R*R),[0,1,mp.inf])*mp.gamma(3+r+extra)
            exact=mp.gamma(3+r+extra)/2*a0**(-mp.mpf(power+1)/2)*mp.gamma(mp.mpf(power+1)/2)
            assert abs(direct/exact-1)<mp.mpf("1e-36")
# Exact retained constant source mark + Einstein-coordinate seagull.
nu,jj,rr=s.symbols("nu jj rr",positive=True)
shapeX=nu+jj-s.Rational(1,2)
shapeZ=3+rr
X,Z=s.symbols("X Z")
def gamma_expect(poly):
    return s.simplify(sum(c*s.rf(shapeX,i)*s.rf(shapeZ,k)
        for (i,k),c in s.Poly(s.expand(poly),X,Z).terms()))
Bs=X-jj-nu
Be=Bs+(Z-shapeZ)/2
assert gamma_expect(Bs)==-s.Rational(1,2)
assert gamma_expect(Be)==-s.Rational(1,2)
assert gamma_expect(Bs**2-X)==s.Rational(1,4)
assert gamma_expect(Be**2-X-Z/4)==s.Rational(1,4)
assert s.simplify(gamma_expect(Be**2)-gamma_expect(Bs**2)-shapeZ/4)==0
print("D383 fixed-M/source algebra, WZ normalization, RR Fourier bounds, SWY moments: PASS")
