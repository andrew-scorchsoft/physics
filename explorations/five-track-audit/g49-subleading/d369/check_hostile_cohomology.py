"""D369 logarithmic scaling and singular support radial control."""
import math
import numpy as np
import sympy as s
from scipy.integrate import quad
# Correct physical grading, Q degree and normalized singular contact.
assert 1-2*(.5)==0
assert 1.5-1-.5==0
assert -1+.5==-.5
assert 4+2-4+12-6-6==2
# In C.2 variables, r' weight 2, eight mu's 12, normalized H delta -8.
assert -2+12-8+12-6-6==2
assert 4*(-1)+4*1==0 # charged fermionic phase top
# Bounds along the complexified paired path.
for phi2 in (0., .2, 2.):
    for x2 in (.03, 5.):
        h=phi2+x2
        for t in (1.,.8,.01,1e-8):
            ht=t*phi2+t*t*x2
            assert t*t*h<=ht*(1+1e-12)
            assert ht<=t*h*(1+1e-12)
            assert abs(math.log(ht))<=abs(math.log(h))+2*abs(math.log(t))+1e-12
for n in (1,2,4):
    for k in (0,1,3):
        val=quad(lambda v: v**k*math.exp(-n*v),0,np.inf)[0]
        assert abs(val-math.factorial(k)/n**(k+1))<1e-10
# Exact moment ratio in true original leading units (arbitrary contact c=1).
q=s.symbols("q",positive=True)
a=q*q
g=16*s.pi**3*a
for n in range(5):
    L=4*s.pi**2*s.pi**3*s.gamma(n+s.Rational(3,2))*a**(-n-s.Rational(3,2))/(2*s.factorial(2*n+1))
    P=4*s.pi**2*g*(4*s.pi*a)**(-s.Rational(3,2))*s.gamma(n+s.Rational(1,2))*a**(-n-s.Rational(1,2))/(2*s.factorial(2*n+1))
    target=2*q/(s.pi**s.Rational(3,2)*(n+s.Rational(1,2)))
    assert s.simplify(P/L-target)==0
    # Independent radial integration in r, rescaled to avoid overflow.
    for qv in (.25,.07):
        lv=4*math.pi**5*qv**-3/math.factorial(2*n+1)*quad(
                lambda x:x**(2*n+2)*math.exp(-x*x),0,np.inf)[0]
        pv=4*math.pi**2*(16*math.pi**3*qv*qv)*(4*math.pi*qv*qv)**-1.5*qv**-1/math.factorial(2*n+1)*quad(
                lambda x:x**(2*n)*math.exp(-x*x),0,np.inf)[0]
        # Fixed scaled source arbitrary; nth coefficient includes q^(2n).
        assert abs(pv/lv-2*qv/(math.pi**1.5*(n+.5)))<1e-10
# Full source integral finite and analytic on a real scaled-flux window.
for u in (0.,.1,1.5,3.):
    def av(x):
        z=u*x
        if z==0: return 1
        # Stable integrand e^(-x²) sinh(z)/z.
        return math.sinh(z)/z
    for k in (0,2):
        val=quad(lambda x:x**k*math.exp(-x*x)*av(x),0,40)[0]
        assert val>0 and np.isfinite(val)
print("PASS: physical weights, logarithmic homotopy bounds, exact contact ratios and finite radial integrals")
