"""Is the spin-summed trace ever zero?  Real pairs, total angular momentum J >= 3 only.  m = 1.  (about a minute)
Two codes: dirac.py (explicit Dirac spinors, spin-orbit projection over the sphere) and helicity.py, a separate one
(chiral representation, helicity states, Wigner d functions, one-dimensional integrals, no contact term at all)."""
import numpy as np
from dirac import *
from helicity import tr2, wg
rng = np.random.default_rng(17)
def setting():
    w = 1+10**rng.uniform(-1.5, .7); w1 = rng.uniform(.3, 1.7)*w; k = max(w1, 2*w-w1)*(1+10**rng.uniform(-3, 0)); return w, *kicks(w, w1, k)
print("1. two codes, integral of t and of |t| over directions (|t| has kinks, so its grids agree less well):")
for _ in range(4):
    w, p1, p2 = setting(); f, g = rng.uniform(-4, 4, (2, 2))
    a = trace(highJ(amp(DIRS, w, p1, p2)[0]), form(p1, *f), form(p2, *g)).real; b = tr2(w, p1, p2, [f], [g])[0].real
    print(f"   w={w:.3f}: {np.sum(W*a):.10e}  {2*np.pi*np.sum(wg*b):.10e};   {np.sum(W*abs(a)):.4e}  {2*np.pi*np.sum(wg*abs(b)):.4e}")
print("2. four traces (f2 f2, f2 f0, f0 f2, f0 f0) as functions of direction: least singular value, each scaled to 1; least/typical mix")
worst = 9; wm = 9; wt_ = 9
for i in range(60):
    w, p1, p2 = setting(); H = highJ(amp(DIRS, w, p1, p2)[0]); e = ((1, 0), (0, 1))
    T = np.array([trace(H, form(p1, *a), form(p2, *b)).real for a in e for b in e]); Tn = T*np.sqrt(W); sv = np.linalg.svd(Tn/np.linalg.norm(Tn, axis=1)[:, None], compute_uv=False)[-1]; worst = min(worst, sv)
    I = lambda f, g: np.sum(W*np.abs(np.kron(f, g)@T)); E = I((1, 1), (1, 1))
    for _ in range(10):
        a, b = rng.uniform(-6, 6, 2); wm = min(wm, I((a, 4*a-3), (b, 4*b-3))/E)
    tn = [(1, (8-3*Q)/2) for Q in (-dot(p1, p1), -dot(p2, p2))]
    assert abs(A(-dot(p1, p1), *tn[0])) < 1e-9*(1+dot(p1, p1)**2); wt_ = min(wt_, I(*tn)/E)
print(f"   60 settings: least singular value {worst:.2e};  600 mixes with Newton's pull: least / Einstein {wm:.2e};  tuned mix (A = 0): least / Einstein {wt_:.2e}")
