"""Independent endpoint identities; no physical amplitude inferred from toy."""
import math
import sympy as s
from scipy.integrate import quad

# Stable differential finite real primitive at standard trinion coordinates.
z,a,b,x=s.symbols("z a b x", positive=True)
assert s.limit(b*s.log(1-z),z,0)==0
assert s.limit(a*s.log(1+x),x,0)==0
assert s.limit(b*s.log(1-x),x,0)==0

# Disk-sphere source period density shell inequality on ordered wedge.
R=s.symbols('R', positive=True)
# Parameter v=(R-x)*y, y in [0, 1/2], x=R*f, f in [0,1/3].
f,y=s.symbols('f y', nonnegative=True)
xm=R*f; vm=(R-xm)*y
D=vm*(R-xm-vm)+xm*(R-xm)
# D-(R-x)(v/2+x) = v (R-x) (1/2-y) >=0.
assert s.expand(D-(R-xm)*(vm/2+xm)-vm*(R-xm)*(s.Rational(1,2)-y))==0
# Numerical exact angular shell expressed using integral over v for fixed x.
# Complete minimum wedge v∈[x,(R-x)/2], density symmetry 6.
def J(R, decay=1.):
    def inner(x):
        A=R-x
        # v(A-v)+x A = c² - (v-A/2)²; analytic integral.
        c=math.sqrt(A*A/4+x*A)
        q=(A/2-x)/c
        return math.exp(-decay*x)*math.atanh(q)/c
    return 6*quad(inner,0,R/3,epsabs=1e-10,epsrel=1e-9)[0]

for R0 in (10.,100.,1e3,1e4):
    j=J(R0)
    bound=18/R0*((math.log(R0))*1 + quad(lambda x:math.exp(-x)*math.log1p(1/(2*x)),0,math.inf)[0])
    assert 0<j<bound
    print(f"R={R0:g} shell={j:.12g}, R/log(R) scaled={j*R0/math.log(R0):.8g}")

# Escaping finite-momentum countermodel.
a_coeff={1:1,2:-3,3:3,4:-1}
for n in (0,1,2):
    assert sum(c*a**n for a,c in a_coeff.items())==0
assert sum(c*a**3 for a,c in a_coeff.items())==-6
I_exact=(44*math.log(2)-27*math.log(3))/2
def phi(x): return math.exp(-x)*(-math.expm1(-x))**3
def integrand(x): return phi(x)/x**3 if x else 1.
I_num=quad(integrand,0,math.inf,epsabs=1e-12)[0]
assert abs(I_num-I_exact)<1e-11
p=s.symbols("p")
assert s.series(s.exp(-p)*(1-s.exp(-p))**3,p,0,5)==p**3-s.Rational(5,2)*p**4+s.Order(p**5)
L=1.3
for z0 in (1e-1,1e-2,1e-3,1e-4):
    direct=z0*quad(lambda t: phi(z0*t)/t**3,L,math.inf,epsabs=1e-14)[0]
    target=z0**3*(I_exact-quad(integrand,0,z0*L)[0])
    assert abs(direct-target) <= 1e-13 + 1e-7*abs(target)
    print(f"z={z0:g} A_escape/z^3={target/z0**3:.12g}")
print(f"nonzero escaping Mellin coefficient: {I_exact:.12g}")
