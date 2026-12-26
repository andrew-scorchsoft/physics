"""Referee's own checks for break-t05-34. Shares no code with scripts/verify.py.
Run: python referee/check.py   (NumPy, SciPy, SymPy, mpmath; under a minute)
A rougher version of part 1, and part 2, were run before the author's folder was opened.
Part 1 was then rewritten in high precision, because the first version was ill-conditioned."""
import numpy as np, sympy as sp, mpmath as mp
from scipy.stats import norm
from scipy.optimize import brentq

print("1. Can later sources buy back coherence?  One traceless, conserved mode")
print("   S_xy = s(t) exp(iqz), q = 1.  Price = int rho(w)|s~(w)|^2 dw, rho = exp(-w^2/4),")
print("   zero for |w|<1 (gapped) or not (control).  s fixed on (-4,0), free on (0,L).")
mp.mp.dps = 60
h = mp.mpf(1) / 2                       # source built from narrow Gaussian blips, spacing h
def cov(t, gap):                        # int rho cos(wt) dw, in closed form with erf
    a = mp.mpf(1) / 4
    full = mp.sqrt(mp.pi / a) * mp.exp(-t * t / (4 * a))
    if not gap: return full
    z = mp.sqrt(a) - mp.mpc(0, 1) * t / (2 * mp.sqrt(a))
    return full - mp.re(full * mp.erf(z))
def leftover(nf, gap):
    n0 = 8
    N = n0 + nf
    c = [cov(j * h, gap) for j in range(N)]
    s = mp.matrix([mp.sin(mp.pi * (i + mp.mpf(1) / 2) / n0) ** 2 for i in range(n0)])
    A = mp.matrix(n0, n0); B = mp.matrix(n0, nf); C = mp.matrix(nf, nf)
    for i in range(n0):
        for j in range(n0): A[i, j] = c[abs(i - j)]
        for j in range(nf): B[i, j] = c[abs(n0 + j - i)]
    for i in range(nf):
        for j in range(nf): C[i, j] = c[abs(i - j)]
    b = B.T * s
    x = mp.lu_solve(C, b)
    base = (s.T * A * s)[0]
    return (base - (b.T * x)[0]) / base, max(abs(v) for v in x)
for nf in (8, 16, 32, 64):
    g, big = leftover(nf, True); u, _ = leftover(nf, False)
    print("   L = %4s   gapped %-10s (largest later source %s)   control %s" % (nf * h, mp.nstr(g, 3), mp.nstr(big, 2), mp.nstr(u, 3)))

print("2. Light bending from h_ij = (4GM/r) n_i n_j (a conformal part does nothing)")
z = sp.symbols('z', real=True); b = sp.symbols('b', positive=True)
r = sp.sqrt(z**2 + b**2)
print("   angle / GM =", sp.simplify(-sp.integrate(sp.simplify(sp.diff(4 / r * z**2 / r**2, b)), (z, -sp.oo, sp.oo)) / 2))

print("3. What Gravity Probe B alone says if the drag is zero on average but noisy")
x, s = 37.2, 7.2
for sig in (0, 2, 10, 20, 40):
    print("   noise %2d mas/yr: two-sided p = %.1e" % (sig, 2 * norm.sf(x / np.hypot(sig, s))))
for p, lab in ((0.05, "95%"), (2 * norm.sf(5), "5 sigma")):
    f = lambda q: 2 * norm.sf(x / np.hypot(q, s)) - p
    print("   excluded at %s only if the noise is below %.1f mas/yr" % (lab, brentq(f, 0, 200)))

print("4. Proposition 4 when the field also has a constant random part (atom at p = 0)")
print("   Atom of weight A, rest mu'.  The pairs (0,q) put 2A mu'(ball) at spacelike sums:")
print("   finite and non-zero, so 'almost no pair lies on one line' is false as written.")
from scipy.integrate import quad
print("   example (tachyon shell p^2 = 1, ball of finite size): mu' of |k|<2 =", round(quad(lambda k: 4 * np.pi * k * k / np.sqrt(k * k - 1) if k > 1 else 0, 1, 2)[0], 3))
