"""The exact limit C_*(s) on the compactness GM/(Rc^2) of a stable star, for any cap s on the squared speed of sound.

By Theorem A it's the compactness of the heaviest star made of p = s(eps - 1). Ordinary double precision.
Run: python curve.py [compactness ...]   (each compactness given is turned into the smallest cap that allows it)
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar, brentq

def star(s, th):
    """Mass and radius of the linear star with p_c/eps_c = s*th. Steps in l = ln(h) are avoided; the variable is r^2."""
    pc = s*th/(1-th)                      # eps_c = 1 + pc/s = 1/(1-th), so p_c/eps_c = s*th
    def f(x, u):                          # x = r^2, u = (w, p) with m = r^3 w
        w, p = u; e = 1 + p/s
        dw = (4*np.pi*e - 3*w)/(2*x) if x > 0 else 0.0
        return [dw, -(e+p)*(w + 4*np.pi*p)/(2*(1-2*x*w))]
    ec = 1 + pc/s
    x0 = 1e-8*s/ec
    w0 = 4*np.pi*ec/3; dp = -(ec+pc)*(w0+4*np.pi*pc)/2
    y0 = [w0 + 4*np.pi*dp/s*x0/5, pc + dp*x0]
    ev = lambda x, u: u[1]; ev.terminal = True; ev.direction = -1
    a = solve_ivp(f, (x0, 1e3), y0, method="DOP853", events=ev, rtol=1e-12, atol=1e-14, first_step=x0)
    x = a.t_events[0][0]; w = a.y_events[0][0][0]
    return x**1.5*w, np.sqrt(x)

def cstar(s):
    g = np.linspace(.3, .97, 24); m = [star(s, t)[0] for t in g]; i = int(np.argmax(m))
    b = minimize_scalar(lambda t: -star(s, t)[0], bounds=(g[max(i-1, 0)], g[min(i+1, 23)]), method="bounded", options=dict(xatol=1e-7))
    M, R = star(s, b.x); return M/R, b.x

if __name__ == "__main__":
    print("  s      C_*(s)     p_c/(s eps_c)")
    for s in (.01, .05, .1, .15, .2, .25, 1/3, .4, .5, .6, .7, .8, .9, 1):
        c, t = cstar(s); print(f"{s:6.4f}  {c:.6f}   {t:.4f}")
    for a in sys.argv[1:]:
        C = float(a); s = brentq(lambda s: cstar(s)[0]-C, .02, 1, xtol=1e-6)
        print(f"compactness {C}: the squared speed of sound must reach at least {s:.4f} of light's (speed {s**.5:.3f} c)")
