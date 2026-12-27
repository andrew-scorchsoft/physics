"""Slow kicks (Q much less than m), pair mass y m: least of the integral of |t| over ALL mixes with Newton's pull at each
kick, J >= 3 pairs only, divided by its trace-only value (f2 = 0, f0 = -3).  Also the plain trace-only strength, two ways."""
import numpy as np
from scipy.optimize import minimize_scalar
import helicity as nl
def strength(y, J3=False, n=400):
    """sum over spins, average over directions, of |X|^2 (m = 1): coupling -m phi psibar psi, two nearly light-like kicks"""
    w = y/2; k = np.sqrt(w*w-1); e, g = np.polynomial.legendre.leggauss(n); z = np.arctanh(k/w); c = np.tanh(z*e)*w/k; g = g*z*(1-np.tanh(z*e)**2)*w/k; s = np.sqrt(np.maximum(1-c*c, 0)); th = np.arccos(np.clip(c, -1, 1))
    out = 0
    for l1 in (.5, -.5):
        for l2 in (.5, -.5):
            # chiral spinors along n (spin l1 / l2); X = ubar[(2 - p1slash)/d1 + (2 - p2slash)/d2]v, p1 = w(1,0,0,1), p2 = w(1,0,0,-1)
            aL, aR = np.sqrt(w-2*l1*k), np.sqrt(w+2*l1*k); bL, bR = np.sqrt(w+2*l2*k), -np.sqrt(w-2*l2*k)
            one = 1.*(l1 == l2); sz = (c*2*l1 if l1 == l2 else -s)               # <l1|sigma_z|l2> about n
            ss = aR*bL+aL*bR                                                    # ubar v / one
            def psl(sg): return w*((aL*bL)*(one+sg*sz)+(aR*bR)*(one-sg*sz))      # ubar pslash v
            d1, d2 = 2*w*(w-k*c), 2*w*(w+k*c); f = (2*ss*one-psl(1))/d1+(2*ss*one-psl(-1))/d2
            if J3:
                L = int(l1-l2)
                for J in range(3): d = nl.dJ(J, 0, L, th); f = f-(2*J+1)/2*np.sum(g*f*d)*d
            out += np.sum(g*f*f)/2
    return out
def least(y):
    Q2 = (1e-4, 2e-4) if y < 15 else (1e-3, 2e-3); nl.grid(80 if y < 15 else 200)
    w = y/2; w1 = (y*y+Q2[1]-Q2[0])/(2*y); p1, p2 = nl.kicks(w, w1, np.sqrt(w1*w1+Q2[0])); e = ((1, 0), (0, 1))
    T = np.array([t.real for t in nl.tr2(w, p1, p2, [a for a in e for b in e], [b for a in e for b in e])]).reshape(2, 2, -1)
    f = lambda x: np.array([x, 4*x-3]); I = lambda x, z: np.sum(nl.wg*np.abs(np.einsum('i,j,ijt->t', f(x), f(z), T)))
    base = I(0, 0); best = (9e9,); sc = 4/y**2
    for x0 in np.r_[-20, -5, -2, -1, -.5, 0, .5, 1, 2, 5, 20]*sc:
        x = x0
        for _ in range(30):
            z = minimize_scalar(lambda v: I(x, v*sc), bracket=(-1, 1)).x*sc; x = minimize_scalar(lambda v: I(v*sc, z), bracket=(-1, 1)).x*sc
        best = min(best, (I(x, z)/base, x, z))
    return best, 2*base, I(1, 1)/base                                              # form(0,-3) = (tr tr)/2, so t = |X|^2/4; average = integral/2
if __name__ == '__main__':
    for y in (2.05, 2.4, 3, 4, 6, 10, 20, 40):
        b, a, E = least(y); print(f"pair mass {y:5} m: |X|^2 all J {strength(y):.4f}, J>=3 {strength(y, True):.4e} (tensor code {a:.4e});  Einstein/trace-only {E:.2e};  least mix/trace-only {b[0]:.3f} at f2 = {b[1]:.3f}, {b[2]:.3f}", flush=True)
