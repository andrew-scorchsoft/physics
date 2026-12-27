"""K06: potentials with a stationary point. sigma = 1 in parts 1 and 2; b = s/sigma is the drift.
1. Tests the two bounds on random wells: lambda_1 <= pi^2/(8 l^2), l = distance from minimum to maximum, and
   lambda_1 <= rate of the parabolic hilltop of curvature eta = max|b'| on any window centred on a stationary point.
2. How strong the curvature must be, as a function of window size, for lambda_1 > 3.
3. Puts a real minimum and maximum into the tuned model; one-variable and two-variable rates, and the change in P(k)."""
import json
import numpy as np
from scipy.special import hyp1f1
from scipy.optimize import brentq
from rate import survives, bisect
from model import solve, spectrum, slope
from momentum import copies

def rate(b, h):
    return bisect(lambda l: survives(b, np.ones_like(b), h, l), 0, 200, 40)

def hill(eta, R):
    """Hilltop b = eta x with absorbing walls at |x| = R: lambda = 2 eta g, 1F1(g; 1/2; -eta R^2) = 0."""
    f = lambda g: hyp1f1(g, 0.5, -eta*R*R); g = 1e-3; 
    while f(g) > 0: g += 1e-3 + g*0.02
    return 2*eta*brentq(f, 1e-9, g)

if __name__ == '__main__':
    rng = np.random.default_rng(1); h = 0.002; x = np.arange(-6, 6, h) + h/2; worst = [0, 0]; used = [0, 0]; big = 0
    for _ in range(1500):
        w, A, B, C = 10**rng.uniform(-1.3, .5), rng.uniform(0, 15), rng.uniform(0, 15), 10**rng.uniform(-1, 2)
        b = A + (B - A)/(1 + np.exp(-x/w)) - C*np.exp(-x*x/2/w**2)
        sgn = np.where(b[:-1]*b[1:] < 0)[0]
        if len(sgn) != 2: continue
        lam = rate(b, h); l = (sgn[1] - sgn[0])*h; used[0] += 1; worst[0] = max(worst[0], lam*8*l*l/np.pi**2)
        big = max(big, l if lam > 3 else 0)
        for c in sgn:
            for R in (0.5, 1., 2.):
                n = int(R/h)
                if c - n < 0 or c + n >= len(x): continue
                eta = np.abs(np.diff(b[c-n:c+n])).max()/h
                if eta*R*R > 300: continue
                used[1] += 1; worst[1] = max(worst[1], lam/hill(eta, R*1.0))
    print(f"1. {used[0]} wells: largest lambda_1/bound = {worst[0]:.3f} (length), {worst[1]:.3f} over {used[1]} windows (curvature)."
          f" Widest well with lambda_1 > 3: l = {big:.3f}; the bound allows {np.pi/np.sqrt(24):.3f}")
    print("2. window R (in sigma): max|(ln V)''| needed within R of a stationary point for lambda_1 > 3")
    for R in (0.7, 0.8, 1, 1.5, 2, 3, 4):
        print(f"   {R}: {'%.3f' % brentq(lambda e: hill(e, R) - 3, 1e-3, 3.2) if hill(1e-3, R) < 3 else 'none'}", end=';')
    print()
    for n, l, H in (('I', .575 - .516, 4.98e-6), ('II', 1.10 - 1.02, 3.23e-6), ('III', .0020, 4.72e-6)):
        print(f"   source model {n}: min-to-max distance = {l/(H/2/np.pi):.0f} sigma")
    t = json.load(open('tuned.json'))['zeta1.0']; q0 = np.array(t['q']); sig = t['sigma']
    ph = np.linspace(q0[0], q0[4], 200001); pm = ph[np.argmin([slope(p, q0) for p in ph])]; smin = min(slope(p, q0) for p in ph)
    lk = np.linspace(33, 37, 41); P0 = spectrum(solve(q0, t['lnV0']), lk)
    print("3. dip width/sigma, min-max distance/sigma, max|(ln V)''|, one-variable rate, two-variable rate, same with friction 60, largest change in P(k), N_end")
    for w, depth in ((.1, 11.6), (.2, 11.6), (.4, 11.6), (.6, 11.6), (.8, 11.6), (1.2, 11.6), (2, 11.6)):
        q = np.append(q0, [depth*sig, pm, w*sig]); hh = min(.1, w/10)*sig
        X = np.arange(pm - 400*sig, pm + 150*sig, hh); a = np.array([slope(p, q) for p in X])/sig
        neg = np.where(a < 0)[0]; l = (neg[-1] - neg[0] + 1)*hh/sig
        l1 = bisect(lambda y: survives(a, np.full_like(a, sig), hh, y), 0, 60, 30)
        two, bl = [], []
        for fr in (3., 60.):                               # friction 60: a check that must return the one-variable rate
            g = copies(q, sig, pm, 0., min(1e-3, w*w/10), 1500, 300, 1500, 3, 0.02, pm + (3*w + 3)*sig, fr)
            two.append(g.mean()); bl.append(g.reshape(8, -1).mean(1).std()/7**.5)
        m = solve(q, t['lnV0']); P = spectrum(m, lk)
        print(f"   {w:5.2f} {l:6.3f} {np.abs(np.diff(a)).max()/(hh/sig):8.1f} {l1:7.2f} {two[0]:6.2f}+-{bl[0]:.2f} {two[1]:6.2f}+-{bl[1]:.2f} {np.abs(P/P0-1).max():9.1e} {m['N'][-1]:.2f}", flush=True)
