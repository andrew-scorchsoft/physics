"""D94. Compare full partial transposes to purity, then integrate the continuum kernel."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, legval
from scipy.special import entr
from scipy.integrate import quad
from rails import trial

# For p = 5 ((1+z)/2)^4, rotational average of p(n)p(m) at fixed
# n.m is sum_l c_l^2 P_l(n.m)/(2l+1) by the addition theorem.
z, w = leggauss(8)
odd = 1 + 2*np.arange(5)
c = odd * ((5*((1+z)/2)**4 * w/2) @ legvander(z, 4))
def pair(x):
    return legval(1-2*x, c*c/odd)
def spin(x):
    return 5*(1-x)**4
def entropy(x):
    return entr(x) - (1-x)*np.log1p(-x)
def integral(a, weight):
    # Reflect and centre the log-coordinate at the moving forward peak.
    scale = max(1., a*np.log(max(a, 1.)))
    def term(y):
        x = np.exp(-y)/scale
        return (weight(x)+weight(1-x))*np.exp(-a*entropy(x)-y)
    lower = np.log(2/scale)
    ans = sum(quad(term, l, u, epsabs=1e-12)[0]
              for l,u in [(lower,1.),(1.,50.)])
    return ans/scale

if __name__ == '__main__':
    for t in [.03,.3,1.]:
        for m in [6,12,24]:
            for a in [0.,.5,5.,50.]:
                flip,fixed,neg,purity = trial(m,a,t)
                pred = (np.hypot(1-t*t,2*t*np.sqrt(purity))-(1-t*t))/4
                assert abs(flip-t)<1e-12 and abs(neg-pred)<1e-11
    assert abs(pair(0)+pair(1)-355/126)<1e-12
    for f in [pair,spin]:
        assert abs(integral(0,f)-1)<1e-12
        for a in [1.,10.,100.]:
            ref = quad(lambda x: (f(x)+f(1-x))*np.exp(-a*entropy(x)),
                       0.,.5,epsabs=1e-13,epsrel=1e-11)[0]
            assert abs(integral(a,f)-ref)<1e-11
    print('a, I(a), F(a), a ln(a) I(a), a ln(a) F(a)')
    for a in [10.,1e4,1e12,1e40,1e100]:
        vals = np.array([integral(a,f) for f in (pair,spin)])
        print(a,*vals,*(a*np.log(a)*vals))
