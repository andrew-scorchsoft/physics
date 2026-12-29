"""D259 audit checks. Needs mpmath, numpy, scipy. Units hbar=c=G=1.
1. Ground-state field variance beside a weakly coupled monopole oscillator:
   imaginary-frequency formula against direct perturbation theory.
2. Successive radial drops of that variance for multipoles l=0..3.
3. The three tidal deformability floors quoted in ../ligo/tidal/."""
from mpmath import mp, mpf, mpc, quad, exp, pi, im, expint, inf, sqrt, besselk
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

mp.dps = 15
print("1. Coupling d=1, gap w=1, massless field: r, formula, direct")
for r in (1, 2, 4):
    formula = quad(lambda x: 2/(1+x*x)*exp(-2*x*r), [0, 1/mpf(r), 6/mpf(r), 40/mpf(r)])/pi/(4*pi*r)**2
    K = lambda s: im(expint(1, -mpc(-s, r))*exp(-mpc(-s, r)))
    c = 1/(4*pi**2*r)
    one = 2*(c*K(mpf(0)))**2                                   # one quantum in both states
    two = 4*c*c*quad(lambda s: r/(s*s+r*r)*K(s), [0, 1, 5, 30, inf])  # vacuum with two quanta
    print("  ", r, mp.nstr(formula, 10), mp.nstr(one+two, 10))

def variance(r, l, m, w):
    k = lambda z: sqrt(pi/(2*z))*besselk(l+mpf(1)/2, z)
    f = lambda x: w/(w*w+x*x)*(x*x+m*m)**(l+1)*k(sqrt(x*x+m*m)*r)**2
    return quad(f, [mpf('1e-12') if m == 0 else 0, 1/mpf(r), 5/mpf(r), 30/mpf(r)])
low = min((a-b)/(b-c) for l in range(4) for m in (0, 0.5, 3) for w in (0.1, 1, 10)
          for r in (0.3, 1, 5) for a, b, c in [[variance(r*s, l, m, w) for s in (1, 2, 4)]])
print("2. Smallest first/second drop on r,2r,4r (Newtonian 2, bound 4):", mp.nstr(low, 6))

def star(pc, s):
    e = lambda p: 1+p/s
    def rhs(lnr, y):
        r = np.exp(lnr); p, m, Y = y; ep = e(p); F = 1-2*m/r; g = m+4*np.pi*r**3*p
        A = (1-4*np.pi*r*r*(ep-p))/F
        Q = 4*np.pi*r*r*(5*ep+9*p+(ep+p)/s)/F-6/F-4*(g/(r*F))**2
        return [-(ep+p)*g/(r*F), 4*np.pi*r**3*ep, -(Y*Y+Y*A+Q)]
    stop = lambda t, y: y[0]
    stop.terminal = True
    r0 = 1e-5
    S = solve_ivp(rhs, [np.log(r0), 5], [pc, 4/3*np.pi*r0**3*e(pc), 2], events=stop, rtol=1e-10, atol=1e-14)
    R = np.exp(S.t[-1]); M = S.y[1, -1]; Y = S.y[2, -1]-4*np.pi*R**3/M; C = M/R
    k2 = 8/5*C**5*(1-2*C)**2*(2+2*C*(Y-1)-Y)/(2*C*(6-3*Y+3*C*(5*Y-8))
         + 4*C**3*(13-11*Y+C*(3*Y-2)+2*C*C*(1+Y))+3*(1-2*C)**2*(2-Y+2*C*(Y-1))*np.log(1-2*C))
    return M, C, 2/3*k2/C**5
print("3. p=s(e-e0) at maximum mass: s, M/R, Lambda")
for s in (1, 1/2, 1/3):
    o = minimize_scalar(lambda q: -star(np.exp(q), s)[0], bounds=(-3, 2), method='bounded', options=dict(xatol=1e-6))
    print("  ", round(s, 4), *np.round(star(np.exp(o.x), s)[1:], 4))
