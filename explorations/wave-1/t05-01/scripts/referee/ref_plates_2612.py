"""Square plates from the closed one-dimensional kernel printed in arXiv 2612.39828, equations E9, E10 and E18
(Layton and Panella, 23 December 2026). It reproduces the author's certified square-plate number and shows
the paper's limit E22: G -> 1 for wide plates at fixed gap, thickness and sideways shift.
Run: python ref_plates_2612.py (a few seconds). Lengths in units of the shift."""
import numpy as np
gx, gw = np.polynomial.legendre.leggauss(20)
def quad(cuts):
    c = np.array(sorted(set(cuts))); l, r = c[:-1, None], c[1:, None]
    return ((r - l)*gx/2 + (l + r)/2).ravel(), ((r - l)*gw/2).ravel()
def graded(lo, hi, pts):
    out = [lo, hi]
    for p in pts:
        for q in p + np.concatenate([[0], np.geomspace(1e-8, hi - lo, 34), -np.geomspace(1e-8, hi - lo, 34)]):
            if lo < q < hi: out.append(q)
    return out
def I(X, Z, W, t):                                      # E10 with a = W
    u, wu = quad(graded(-W, W, [0, -X])); w, ww = quad(graded(-t, t, [0, -Z]))
    r = np.hypot(X + u[:, None], Z + w[None, :])
    K = 2*W*np.arcsinh(W/r) - 2*(np.hypot(W, r) - r)      # E9
    return np.einsum('i,j,ij->', wu*(W - abs(u)), ww*(t - abs(w)), K)/t**2
def G(W, t, d, dx): return (I(0, 0, W, t) - I(dx, 0, W, t))/(I(0, d, W, t) - I(dx, d, W, t))
print("side 2, t 0.1, gap 0.1, shift 1: G = %.8f (author certified 1.33427940)" % G(2, .1, .2, 1))
for W in (1, 2, 5, 20, 100, 1000, 10000):
    print("W/shift = %5d, t = 0.1, d = 0.2:  G = %.5f     t = 0.5, d = 1: G = %.5f" % (W, G(W, .1, .2, 1), G(W, .5, 1., 1)))
