"""D368: exact radial moment checks for the geometric eight-spin remainder."""
from functools import lru_cache
import math
import numpy as np
from scipy.integrate import quad
import sympy as sy
import mpmath as mp

# Exact independent beta integrals after modular transformation.
x,b,c = sy.symbols("x b c", positive=True)
p = (2-4*x+x*x)/(1+x)**8
beta = lambda j: sum(coef * sy.factorial(j+i)*sy.factorial(6-j-i)/sy.factorial(7)
                     for i,coef in enumerate([2,-4,1]))
assert beta(0)==sy.Rational(1,5)
assert beta(1)==sy.Rational(1,60)
assert beta(2)==0
assert sy.diff(x**-2*sy.exp(-b/x),x,2).simplify() == (
    sy.exp(-b/x)*(b*b-6*b*x+6*x*x)/x**6).simplify()
assert sy.simplify(6*sy.factorial(5)/(b+c)**6-6*b*sy.factorial(6)/(b+c)**7
    +b*b*sy.factorial(7)/(b+c)**8
    -720*(2*b*b-4*b*c+c*c)/(b+c)**8)==0
print("beta checks: ∫p dx = 1/5; ∫x²p dx = 0.")

# Numerically integrate *direct* odd trace, with modular exponentially convergent
# expression only on the small-u side where direct subtraction is ill conditioned.
mp.mp.dps=45
pi=mp.pi
A=1/(16*pi**2)
def sig(n): return sum(d for d in range(1,n+1) if n%d==0)
sigma=[(n,sig(n)) for n in range(1,65)]
def deltaO(u):
    if u<=mp.mpf("0.4"):
        def d2(b):
            return mp.exp(-b/u)*(b*b-6*b*u+6*u*u)/u**6
        return sum(s*(-d2(2*pi*n)+d2(pi*n)/2) for n,s in sigma)/(2*pi**2)
    return 2*sum(m**3*(z:=mp.exp(-2*pi*u*m))*(1+z)/(1-z)**3
                 for m in range(1,65,2))-A/u**4

zeta5=mp.zeta(5)
Rzero=31*zeta5/(84*pi**2)
R0=3*zeta5/(16*pi**4)
for k,expected in [(0,R0),(1,7*mp.zeta(3)/(960*pi**4)),(2,mp.mpf(0)),(3,-1/(128*pi**6)),(4,-3*mp.log(2)/(16*pi**8))]:
    # The subtracted cylinder length integral converges at both endpoints.
    M=mp.factorial(k)/(2*pi)**(k+1)*mp.quad(lambda u: u**(k-2)*deltaO(u),
                                           [0,mp.mpf("0.4"),1,4,mp.inf])
    assert abs(M-expected)<mp.mpf("1e-35"), (k,M,expected)
    print(f"moment k={k}: {mp.nstr(M,18)}")
Z=mp.quad(lambda u: deltaO(u)/u**3,[0,mp.mpf("0.4"),1,4,mp.inf])
assert abs(Z-Rzero)<mp.mpf("1e-35")
print("R(0) =",mp.nstr(Z,18))

# Independently generate rational spectral sum R(h), without q modular
# evaluation or analytic continuation. Product series converges for every h>=0.
# Use a modest finite N for tests with rigorous convergence shown in RADIAL.md.
N=8192
ns=np.arange(1,N+1,dtype=float)
sg=np.zeros(N)
for j in range(1,N+1):
    sg[j-1::j]+=j
b1=np.pi*ns; b2=2*b1
def R(h):
    c=2*np.pi*h
    def K(b): return (2*b*b-4*b*c+c*c)/(b+c)**8
    return 360/np.pi**2*np.dot(sg,-K(b2)+.5*K(b1))
assert abs(R(0)-float(Rzero))<1e-13
for h in [0,.11,.47,1.,5.]:
    # R(h) equals the absolutely convergent cylinder subtraction as a check.
    exact=mp.quad(lambda u: deltaO(u)*mp.exp(-2*pi*h/u)/u**3,
                  [0,mp.mpf("0.4"),1,4,mp.inf])
    assert abs(R(h)-float(exact))<1e-13, (h,R(h),exact)
print("direct oscillator subtraction vs rational modular sum agrees at five h.")

# K_n as derived in RADIAL.md: stable integration with rescaled h=q z where
# relevant. For numerical F_n use direct one-dimensional quadrature when z
# large and rescaled variable otherwise. Difference F0-1 suffers no loss
# because expm1 is evaluated on integrand.
@lru_cache(None)
def F(n,q_over_h,subtract=False):
    z=q_over_h*q_over_h
    if z<=1:
        if subtract:
            val=quad(lambda v: v**(2*n+1)*np.exp(-v)*np.expm1(-z*v*v),0,50,
                     epsabs=1e-12,epsrel=1e-10)[0]
        else:
            val=quad(lambda v: v**(2*n+1)*np.exp(-v-z*v*v),0,70,
                     epsabs=1e-12,epsrel=1e-10)[0]
        return val/math.factorial(2*n+1)
    s=q_over_h
    val=quad(lambda u: u**(2*n+1)*np.exp(-u/s-u*u),0,12,
             epsabs=1e-12,epsrel=1e-10)[0]/(s**(2*n+2)*math.factorial(2*n+1))
    return val-1 if subtract else val

# Test limits by quadrature, recording the slower convergence of the boundary
# layer n=2 (which is O(q |log q|)-like in scaled coefficient).
target=[-6*float(R0),float(R0),float(Rzero)*math.sqrt(math.pi)/10]
def scaledK(n,q):
    if n<2:
        def fun(y):
            h=math.exp(y)
            if n==0:
                return h**3*R(h)*F(0,q/h,True)/q**2
            return h*R(h)*F(1,q/h)
        cuts=[-40.,math.log(q),0.,math.log(250.)]
    else:
        def fun(y):
            z=math.exp(y)
            return R(q*z)*F(2,1/z)/z
        cuts=[-40.,0.,-math.log(q),math.log(250/q)]
    return sum(quad(fun,l,r,epsabs=2e-10,limit=180)[0]
               for l,r in zip(cuts,cuts[1:]))
for q in [.01,.001,.0001,.00001,.000001]:
    got=[scaledK(n,q) for n in range(3)]
    print(f"q={q:g}: scaled K_n {got}, targets {target}")
    if q==.000001:
        for a,b in zip(got,target):
            assert abs(a-b)<.01*abs(b), (a,b)
print("All D368 radial checks passed.")
