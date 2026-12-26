"""The gap rule on the expanding half, one wavenumber at a time. Run: python gap.py   (under a minute)

x = k tau = -k eta > 0 is the physical wavenumber in units of H. It falls as time goes on; x -> 0 is the far future.
K_{i nu}(ix) = int_0^inf exp(-i x cosh s) cos(nu s) ds, so with one weight for all masses nu the helicity-2 part of the
decoherence form is, up to a constant,
    D(b) = int ds |B(+-cosh s)|^2,   B(w) = Fourier transform of x^{3/2} b(x).
w = frequency/wavenumber, so D sees |w| > 1 only: a gap. (Weight 1+nu^2 adds |dB/ds|^2.)
Causal, for a record finished at x0: no response to sources at x < x0, which are later. The largest causal response to b, per unit
sqrt(4MD), is the D-distance from b to the sources in 0 < x < x0. Solved by QR/SVD on the square root of D, so numbers
far below 1e-8 are safe.
"""
import numpy as np
from scipy.special import jv, spherical_jn
ok = True
def rep(n, c, x=""):
    global ok; ok &= bool(c); print("PASS " if c else "FAIL ", n, x)

def atoms(dy, wm=12., top=1e5, r=1.02):
    """nodes w and square-root weights for dw/sqrt(w^2-1), fine near w = 1, geometric in the tail"""
    y = np.arange(dy/2, np.sqrt(wm-1), dy); w = 1+y*y; q = 2*dy/np.sqrt(2+y*y)
    g = [(np.sqrt(w[-1]-1)+dy/2)**2+1]
    while g[-1] < top: g.append(g[-1]*r)
    g = np.array(g); w = np.r_[w, np.sqrt(g[1:]*g[:-1])]; q = np.sqrt(np.r_[q, np.diff(np.arccosh(g))])
    return np.r_[-w[::-1], w], np.r_[q[::-1], q]
def hats(x0, x1, h, W, q):
    c = np.arange(x0+h, x1-h/2, h); return (q*np.sinc(W*h/2/np.pi)**2)[:, None]*np.exp(1j*np.outer(W, c))
def resid(U, b):
    r = b-U@(U.conj().T@b); r -= U@(U.conj().T@r); return np.linalg.norm(r)
def span(A):
    U, s, _ = np.linalg.svd(A/np.linalg.norm(A, axis=0), full_matrices=False); return U[:, s > 1e-13*s[0]]
def sj(m, z, d=False):
    v = spherical_jn(m, np.abs(z), derivative=d); return v*np.sign(z)**(m+d)

# 1. Transfer function inside the gap: a source exp(-i w0 x) for ALL x > x0, so there is no switching to blame.
print("1. largest causal response to steady motion at frequency w0 k; record at physical wavenumber x0 (units of H)")
W, q = atoms(.01); X = (4, 8, 12, 16, 20, 24); sl = {}; tab = {w: [] for w in (0., .5, .8)}
for x0 in X:
    n = 30+x0; h = x0/2; ph = q*np.exp(1j*W*h)
    U = span(ph[:, None]*np.array([jv(m, W*h) for m in range(n)]+[sj(m, W*h) for m in range(n)]).T)
    for w0 in tab: tab[w0].append(resid(U, q*1j*np.exp(1j*(W-w0)*x0)/(W-w0)))
for w0, d in tab.items():
    sl[w0] = np.polyfit(X, np.log(d), 1)[0]
    print(f"   w0={w0}:", " ".join("%.2e" % r for r in d), f" slope {sl[w0]:.4f}, predicted {-.5*np.sqrt(1-w0**2):.4f}")
rep("the bound exp(-(x0/2) sqrt(1-w0^2)) is right, and sharp", all(abs(v+.5*np.sqrt(1-w**2)) < .002 for w, v in sl.items()))

# 1b. Same with weight 1+nu^2 (heavier fields count more). Trial sources vanish at 0 and cancel the step at x0.
W, q = atoms(.01, top=3e3); sh = np.sign(W)*np.sqrt(W*W-1); d = []
for x0 in X:
    h = x0/2; e = np.exp(1j*W*h); J = lambda m: 2*h*1j**m*e*sj(m, W*h)
    dJ = lambda m: 2*h*1j**m*e*(1j*h*sj(m, W*h)+h*sj(m, W*h, True))
    both = lambda f, df: np.r_[q*f, q*sh*df]
    A = np.array([both(J(m-1)-J(m+1), dJ(m-1)-dJ(m+1)) for m in range(1, 45+x0)]).T
    s = 1j*np.exp(1j*W*x0)/W
    b = both(s+(J(0)+J(1))/2, 1j*x0*s-s/W+(dJ(0)+dJ(1))/2)
    d.append(resid(span(A), b))
s1 = np.polyfit(X[2:], np.log(d[2:]), 1)[0]
print("   weight 1+nu^2, w0=0:", " ".join("%.2e" % r for r in d), f" slope of last four {s1:.3f}")
rep("changing the mass weight changes the prefactor, not the exponent", abs(s1+.5) < .06)

# 2. An explicit causal element: Phi = exp(i w x0/2-(x0/2) sqrt(1-w^2))/(1+sqrt(1-w^2))^3, analytic away from |w| >= 1.
def T(x, x0):
    s = np.linspace(0, 9, 400001); ds = s[1]-s[0]; w, sh = np.cosh(s), np.sinh(s)
    f = (np.exp(.5j*x0*(w+sh))/(1-1j*sh)**3-np.exp(.5j*x0*(w-sh))/(1+1j*sh)**3)*np.exp(-1j*w*x)*sh; f[0] *= .5
    return 2*np.real(np.sum(f)*ds)/(2*np.pi)
ins = [abs(T(x, 6.)) for x in (.5, 2., 4., 5.5)]; out = [abs(T(x, 6.)) for x in (6.5, 7.5, 9., 12.)]; neg = [abs(T(x, 6.)) for x in (-.5, -2., -6.)]
rep("2. my own example, built only from |w| > 1, vanishes for 0 < x < 6 and not beyond", max(ins) < 1e-6 and min(out) > 1e-3,
    "inside %.0e, beyond " % max(ins)+" ".join("%.3f" % o for o in out))
rep("   carried into the other half it isn't zero, so it isn't causal on the whole space", max(neg) > 1e-3, " ".join("%.3f" % n for n in neg))

# 3. Prompt response: a short packet (time spread sig/k, centred 3 sig/k before the record), not a steady source.
print("3. prompt causal response as a fraction of sqrt(4MD), packet at frequency w0 k with sig = 2")
W, q = atoms(.004, wm=30, r=1.03); print("      x0   w0=0.5   w0=1.2   w0=1.5   w0=2     w0=3"); P = {}
for x0 in (16, 32, 64, 128):
    U, _ = np.linalg.qr(hats(0, x0, .15, W, q)); P[x0] = []
    for w0 in (.5, 1.2, 1.5, 2., 3.):
        b = q*np.exp(1j*(W-w0)*(x0+6))*np.exp(-(W-w0)**2*2.); P[x0].append(resid(U, b)/np.linalg.norm(b))
    print(f"   {x0:5d}  ", "  ".join("%.1e" % r for r in P[x0]))
rep("prompt response survives above light-crossing frequency, but fades as the horizon recedes",
    P[128][3] > .5 and all(P[128][i] < .5*P[16][i] for i in range(3)))

# 4. Invariant noise. Fix the source at x' < 2 and vary the RECORD. Causality: no response for records at x > 2, back
#    to the beginning at X. With noise from the same family, the allowed response is again a distance.
W2 = 1.5; b = q*np.exp(1j*(W-W2))*np.exp(-(W-W2)**2*.3**2/2); r4 = []
for Xb in (4, 16, 64, 128):
    U, _ = np.linalg.qr(hats(2, Xb, .15, W, q)); r4.append(resid(U, b)/np.linalg.norm(b))
rep("4. noise in the invariant family too: allowed response falls as the beginning recedes (limit 0 is proved)", all(np.diff(r4) < 0) and r4[-1] < .3,
    " ".join("%.2f" % r for r in r4))
raise SystemExit(not ok)
