"""Checks Theorem A of PROOF.md by brute force. Usage: python theorem.py [cases, default 60] [seed]
In the region r1 > 0, r2 >= 0, r3 >= 2 r1, |r4| <= r2 + (r3 - 2 r1)/2, beta = 0, the potential is a straight line in alpha1,
so each set of the other couplings has one critical alpha1. We find it twice:
  A. from the theorem (a two-variable search over the bidoublet's shape, or the closed form when l4 = alpha2 = 0),
  B. by maximising -(V4 at alpha1 = 0)/(x (A+B)) directly over all 20 real field components.
B can only fall short of the truth. If B ever beats A, the theorem is wrong."""
import sys
import numpy as np
from scipy.optimize import minimize
from lrmodel import V4, fields
def h_of(c, xi, w):
    F = c['l1'] + (c['l3'] + 2*c['l2']*np.cos(2*w))*xi**2 + 2*c['l4']*xi*np.cos(w)
    m = 2*c['a2']*xi*np.cos(w) + c['a3']/2 - abs(c['a3'])/2*np.sqrt(np.maximum(0, 1 - xi**2))
    return F, m + 2*np.sqrt(np.maximum(c['r1']*F, 0))
def critA(c):
    X, W = np.meshgrid(np.linspace(0, np.pi/2, 1001), np.linspace(0, np.pi, 361)); F, h = h_of(c, np.sin(X), W)   # xi = sin X
    if F.min() <= 1e-3: return None
    k = np.unravel_index(h.argmin(), h.shape); best = h.min()
    r = minimize(lambda v: h_of(c, np.sin(np.clip(v[0], 0, np.pi/2)), v[1])[1], [X[k], W[k]], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-14))
    return -min(best, r.fun)
def closed(c):
    """l4 = alpha2 = 0: the corollary of Theorem A, solved for alpha1."""
    k = c['l3'] - 2*abs(c['l2']); d = abs(c['a3'])/2; m = c['a3']/2; l1, r1 = c['l1'], c['r1']
    out = -(m - d + 2*np.sqrt(l1*r1))
    if k < 0 and d*d*l1 < 4*r1*k*k: out = max(out, -(m + np.sqrt((l1 + k)*(4*r1 + d*d/k))))
    return out
def critB(c, rng, starts=24):
    c0 = dict(c, a1=0.); I = np.eye(20)*1e-5
    def f(v):
        P, L, R = fields(v); x = (abs(P)**2).sum((1, 2)); s = (abs(L)**2 + abs(R)**2).sum((1, 2))
        return V4(c0, P, L, R)/np.maximum(x*s, 1e-12)
    def fg(w):
        e = f(np.concatenate([w[None], w + I, w - I])); return e[0], (e[1:21] - e[21:])/2e-5
    pool = rng.normal(size=(6000, 20)); pool[:3000, [4, 5, 6, 14, 15, 16]] *= .02
    order = np.argsort(f(pool))[:starts]
    return -min(minimize(fg, pool[k], jac=True, method='L-BFGS-B', options=dict(maxiter=500)).fun for k in order)
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    done = 0; over = -9; under = -9; cl = 0; used3 = 0
    while done < n:
        U = rng.uniform; simple = done % 2 == 0
        c = dict(l1=U(.2, 2), l2=U(-.7, .7), l3=U(-1.5, 2), l4=0 if simple else U(-.7, .7), r1=U(.05, 2), a2=0 if simple else U(-1, 1), a3=U(-3, 3))
        c['r2'] = U(0, 1.5); c['r3'] = 2*c['r1'] + U(0, 2); lim = c['r2'] + (c['r3'] - 2*c['r1'])/2; c['r4'] = U(-1, 1)*lim
        A = critA(c)
        if A is None: continue
        if simple: cl = max(cl, abs(closed(c) - A)); used3 += c['l3'] - 2*abs(c['l2']) < 0
        B = critB(c, rng); done += 1; over = max(over, B - A); under = max(under, A - B)
    print(f'{n} random sets. Largest amount by which any field beat the theorem: {over:.1e} (must be about 0). Largest shortfall of the search: {under:.1e}')
    print(f'Closed form against grid, {(n+1)//2} sets ({used3} with l3 < 2|l2|): largest difference {cl:.1e}')
    # planted fault: outside the region the theorem must fail
    c = dict(l1=6.8, l2=0, l3=0, l4=0, r1=1, r2=-.95, r3=.25, r4=0, a2=0, a3=5)
    print(f'Planted fault (r2 < 0): fields beat the formula by {critB(c, rng) - critA(c):.3f} (must be clearly positive)')
