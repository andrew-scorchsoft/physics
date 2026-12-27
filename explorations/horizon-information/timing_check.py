"""Two travel-time quadratures, arrival threshold and a null transport check."""
from math import sqrt, exp, atan, pi, sin, cos
import warnings
from scipy.integrate import quad, IntegrationWarning, solve_ivp
from scipy.optimize import brentq
import sympy as sp

b, rp = .5, .52
d = rp-b


def times(lam, alpha):
    # Piecewise integration in arctan((r-b)/ell) avoids a singularly narrow peak.
    mass = b*alpha*lam**2
    ell = lam*sqrt(1+2*alpha)
    def ratio(t):
        r = b + ell*sin(t)/cos(t)
        return 1/(1+2*mass*cos(t)**2*(b-r)/(b*r*ell**2))
    lo, hi = -atan(b/ell), atan(d/ell)
    def segment(start, stop):
        pts = [start+(stop-start)*10.0**(-k) for k in range(1,14)]
        return quad(ratio,start,stop,epsabs=1.e-12,epsrel=1.e-12,points=pts)[0]/ell
    B = segment(0,hi)
    S = B + segment(lo,0)
    L = atan(d/lam)/lam*sqrt((d*d+lam*lam)/(d*d+lam*lam+2*mass/rp))
    return L,B,S


def threshold():
    warnings.simplefilter("error", IntegrationWarning)
    for j in (4,6,8,10):
        lam = sqrt(2*exp(-j*pi))
        def residual(alpha):
            L,_,S = times(lam,alpha)
            return S-L
        alpha = brentq(residual,1,2,xtol=1e-14)
        slope = (alpha-1.5)/lam
        L,B,_ = times(lam,lam)
        # Check against an IVP for rescaled travel time with radius as variable.
        # Here M=b lambda^3, scaled shift tends to pi/2.
        def eq(r, state):
            return [-lam/((r-b)**2+lam**2+2*b*lam**3/r)]
        sol = solve_ivp(eq,(rp,b),[0.],method="DOP853",rtol=3.e-12,atol=2.e-14)
        assert sol.success and abs(sol.y[0,-1]-lam*B) < 2e-8
        print(f"j={j}: Mcrit/(b lambda^2)={alpha:.9g}, slope={slope:.7g}, "
              f"shift/(pi/2)={2*(L-B)/pi:.8g}")
    assert abs(slope+8/(pi*b)) < 0.01
    assert abs(2*(L-B)/pi-1) < 1.e-4


def symbols():
    r,A,B,om,lu,phiu,q = sp.symbols("r A B om lu phiu q",positive=True)
    D = om/(2*A)
    A_u = lu*A+r*phiu**2/2
    B_u = A*B/r-om*(q-1)/(4*r)
    assert sp.simplify(lu-A_u/A+r*phiu**2/(2*A)) == 0
    assert sp.simplify((-A*B+r*B_u)/(-A)-D*(q-1)/2) == 0
    dq, phiv = sp.symbols("dq phiv")
    mu_v = -B*dq/2 + r**2*A*phiv**2/om
    mu_u = -A*dq/2 + r**2*B*phiu**2/om
    flux = r**2*((phiv/D)**2-(B*phiu/(A*D))**2)/2
    assert sp.simplify((mu_v-B*mu_u/A)/D-flux) == 0
    # Sharp comparison for a quiet gap: integrate the speed, verifying
    # the sine-test bound as well for C=1 through the initial radius.
    for lam, mass in ((.01,.0002),(.001,.000001),(.0005,.0001)):
        _,time,_ = times(lam,mass/(b*lam**2))
        span = 2*time
        assert (lam**2*b/(4*rp)+mass/(2*rp)) <= (pi/(2*span))**2


if __name__ == "__main__":
    symbols()
    threshold()
