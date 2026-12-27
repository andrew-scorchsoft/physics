"""Referee checks for Gravity 26. Standalone (numpy, scipy, sympy). A few seconds. Supports G26.md."""
from math import sqrt
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar

L = 3.0; RN = 1/sqrt(L); g = lambda r: r-L*r**3/3; h = lambda r: 1-L*r*r
kw = dict(rtol=1e-11, atol=1e-14, method="DOP853")


def fstar(A2, x):
    """Rate with Y_F(x) = A2 (manuscript eqs barrier, rates)."""
    def mis(F):
        s = solve_ivp(lambda t, y: [4*F-t*sqrt(max(y[0], 0))/sqrt(1-t)], [0, x], [0.], **kw)
        return s.y[0, -1]-A2
    lo = A2/(4*x)
    return brentq(mis, lo*(1-1e-9), 4*lo+4*x**3+1e-9, xtol=1e-15, rtol=1e-14)


def dust(y):
    return quad(lambda u: 1/sqrt(1+u**3), 0, y, epsabs=1e-14)[0]/y


def record(yb, y0=8.):
    R = dust(yb)
    J = quad(lambda y: h(dust(y))/(y*y*sqrt(1+y**3)), yb, y0, epsabs=1e-13)[0]
    return R, yb*(sqrt(1+yb**3)*R-1), J


print("1. Identities, symbolically (S'=h, stress, comparison equation)")
lam = sp.symbols('lam'); LL = sp.symbols('Lambda', positive=True)
R = sp.Function('R')(lam); S = sp.Function('S')(lam)
hh = 1-LL*R**2; two_m = R-LL*R**3/3-S*R.diff(lam); vp = 2*R/S
f_r = two_m/R**2-2*LL*R/3
sub = lambda e: sp.simplify(e.doit().subs(S.diff(lam), hh).doit())
assert sub(vp.diff(lam)+f_r*vp**2/2) == 0
assert sub(two_m.diff(lam)/2+S*R.diff(lam, 2)/2) == 0
print("   ok")

print("2. The threshold with a profile that is NOT cosmological: R = q(1-exp(-l-1)), q<R_N")
q = .97*RN; b = 1.; Rp = lambda s: q*(1-np.exp(-s-1)); dR = lambda s: q*np.exp(-s-1)
J = quad(lambda s: h(Rp(s)), 0, b)[0]; C = .3*g(Rp(0))/dR(0)
S0 = lambda s: C+quad(lambda t: h(Rp(t)), 0, s)[0]
m = [(g(Rp(s))-S0(s)*dR(s))/2 for s in np.linspace(0, b, 9)]
assert m[0] > 0 and np.all(np.diff(m) > 0)
print("   2m(0..b) increasing and positive:", np.round(2*np.array(m), 5), " Nariai", round(g(RN), 5))

print("3. Asymptotics: F* = A^2/4x + A x/10 + A x^2/28 + (A/48+3/400) x^3 + ...")
for x in (.04, .02, .01):
    A = .7; F = fstar(A*A, x)
    r2 = (F-A*A/4/x-A*x/10)/(A*x**2)
    r3 = (F-A*A/4/x-A*x/10-A*x*x/28)/x**3
    print(f"   x={x}: coefficient2 {r2:.6f} (1/28={1/28:.6f}); coefficient3 {r3:.5f} ({A/48+.0075:.5f})")

print("4. Forward test of necessity (random capped rates, C=0+) and sufficiency (F slightly above)")
Rb, p, J = record(2.8); x = h(Rb); A2 = L*(J*p)**2; Fs = fstar(A2, x)
rng = np.random.default_rng(1)


def stops(rate):
    def ev(v, z): return z[1]
    def ex(v, z): return z[0]-RN*(1-1e-12)
    ev.terminal = ex.terminal = True
    s = solve_ivp(lambda v, z: [z[1]/2/z[0], h(z[0])*z[1]/2/z[0]-2*rate(v)], [0, 60], [Rb, J*p],
                  events=[ev, ex], max_step=.02, rtol=1e-9, atol=1e-13)
    return len(s.t_events[0]) > 0
for k in range(20):
    c = rng.uniform(0, 1, 6)*rng.choice([.2, 1]); w = rng.uniform(1, 200, 6)
    assert not stops(lambda v: .999*Fs*(1-c@np.sin(w*v)**2/6))
assert stops(lambda v: 1.001*Fs)
print(f"   F*={Fs:.8f}: 20 random rates below .999F* never stop before R_N; 1.001F* stops")

print("5. The ingoing expansion at the last cut carries the bound. Same record, S(b)=s*J")
Fb = 3*J*J*2.8**5/8
for s in (1, .5, .1, .01):
    print(f"   s={s}: max(F*,Fb) = {max(fstar(A2*s*s, x), Fb*s*s):.8f}")
print("   s<1 needs C=S(0)<0 (theta_n>0 at first cut, white-hole side) or T_kn>0 on the record")

print("6. Null-dust metric in coordinates (l,w), r=R-S w/2R, is regular through S=0")
w, R0, R1, R2, S0_, e = sp.symbols('w R0 R1 R2 S0 e')
Rs = R0+R1*e+R2*e**2/2; Ss = S0_+(1-LL*R0**2)*e
r = Rs-Ss*w/(2*Rs); rl = r.diff(e).subs(e, 0); r0 = r.subs(e, 0)
tm = R0-LL*R0**3/3-S0_*R1; f = 1-tm/r0-LL*r0**2/3
G = sp.factor(sp.cancel(sp.together(4*R0*rl/S0_-4*R0**2*f/S0_**2)))
lim = sp.simplify(G.subs(S0_, 0)); print("   g_ll at S=0:", lim)
assert lim.is_finite is not False and not lim.has(sp.zoo)
R0v, p0 = dust(8.), 8*(sqrt(513)*dust(8.)-1)
for s in (.5, .1, .01):
    C = -(1-s)*J; print(f"   s={s}: C={C:.5f}, 2m(0)={g(R0v)-C*p0:.5f} (>0; Nariai {g(RN):.5f})")

print("7. Rate per proper time of the geodesic static observer of the final hole")
fmax = lambda Rf: 1-(1.5*g(Rf)*sqrt(L))**(2/3)
for yb in (2.8, 2.791, 2.7902):
    Rb, p, J = record(yb); x = h(Rb); A2 = L*(J*p)**2

    def cost(xf):   # constant Kodama rate that stops at xf, then divide by sqrt(fmax)
        def mis(F):
            s = solve_ivp(lambda t, y: [4*F-t*sqrt(max(y[0], 0))/sqrt(1-t)], [xf, x], [0.], **kw)
            return s.y[0, -1]-A2
        lo = A2/4/(x-xf); F = brentq(mis, lo*(1-1e-9), 4*lo+1e-3, rtol=1e-13)
        return F/sqrt(fmax(sqrt((1-xf)/L)))
    o = minimize_scalar(lambda t: cost(t*x), bounds=(.05, .95), method="bounded")
    print(f"   x_b={x:.6f}: best x_f/x_b={o.x:.4f}, min rate * x_b^2/(2A^2) = {o.fun*x*x/2/A2:.5f};"
          f" F*x_b/(A^2/4) = {fstar(A2, x)*4*x/A2:.5f}")
