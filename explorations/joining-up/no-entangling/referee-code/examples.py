"""Referee's own checks of PROOF.md section 5 and of blind/REPORT.md step 4. Shares no code with either.

1. The receiver inequality E*(X)E*(X)^+ <= E*(X^+X). Holds for channels made by local operations. Fails for a swap,
   which never entangles a product of pure states. So it needs helper systems.
2. Drag c w^5 beyond first order: does a damped oscillator run away? And a drag with a frame that doesn't.
3. The finite total for both drags, F = 1/s, strength s^2, pairs above s = 4 m^2.
4. Section 5.1: the commutator of S(x) with S(y) outside the light cone, and the kick rate 5.37.
5. The Riesz step can be skipped: the measure argument with noise made only of spikes.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import k0, k1
rng = np.random.default_rng(1227)
H = lambda a: a.conj().T
cg = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)

def receiver():
    d = 3; lo = 9; sym = 9
    vac = np.eye(d)[:, :1]
    for _ in range(3000):
        # measure 2 (random POVM), then rotate 1 out of its vacuum by an amount set by the result
        n = rng.integers(2, 7); P = [cg(d, d) for _ in range(n)]; P = [p@H(p) for p in P]
        w, U = np.linalg.eigh(sum(P)); S = U@np.diag(w**-.5)@H(U); P = [S@p@S for p in P]
        out = []
        for _ in P:
            v = vac + rng.exponential(.3)*cg(d, 1); v /= np.linalg.norm(v); out.append(v@H(v))
        E = lambda X: sum(p*np.trace(o@X) for p, o in zip(P, out))
        X = vac@H(cg(d, 1)*np.array([[0], [1], [1]])); lo = min(lo, np.linalg.eigvalsh(E(H(X)@X) - E(X)@H(E(X)))[0])
    s = np.zeros((3, 3)); s[0, 1] = 1                       # |0><a|. For a swap E*(X) = X
    print(f"1. Measure 2, act on 1 (3000 random channels): lowest eigenvalue of E*(X+X) - E*(X)E*(X)+ is {lo:.1e}")
    print(f"   Swap: lowest eigenvalue {np.linalg.eigvalsh(H(s)@s - s@H(s))[0]:+.0f}. It never entangles pure products, and the vacuum stays dark")

def runaway():
    print("2. Damped oscillator, w0 = 1, x ~ exp(-iwt). Im w > 0 is a runaway")
    for eps in (1e-1, 1e-3, 1e-6):
        r5 = np.roots([-1j*eps, 0, 0, -1, 0, 1]); r1 = np.roots([-1, -1j*eps, 1])
        print(f"   drag eps w^5, eps = {eps:.0e}: fastest runaway Im w = {r5.imag.max():9.3f} (eps^(-1/3) cos 60 = {eps**(-1/3)/2:.3f})"
              f";  plain friction: {r1.imag.max():+.1e}")
    # drag eps w^(3/2): force -eps p^(3/2) x, p = -iw. Look for zeros of 1 + p^2 + eps p^(3/2) with Re p > 0 by winding number
    for eps in (1e-3, 1, 30):
        y = np.r_[np.linspace(-200, 200, 400001)]; th = np.linspace(np.pi/2, -np.pi/2, 200001)
        path = np.r_[1e-6 + 1j*y, (1e-6 + 200*np.exp(1j*th))]
        f = 1 + path**2 + eps*path**1.5
        print(f"   drag {eps} w^(3/2): number of runaways {round(np.unwrap(np.angle(f))[-1]/2/np.pi - np.unwrap(np.angle(f))[0]/2/np.pi):d}")

def totals():
    print("3. Least G1 + G2 for a real two-way F = 1/s with the same drag on both, times s^2, over all pairs with s < smax")
    c = .01
    for name, D in (("c w^5", lambda w, k: c*w**5), ("c w^(3/2) (1+k^2)^2", lambda w, k: c*w**1.5*(1 + k*k)**2)):
        def inner(s):                                            # d3k/(2w) = 2 pi k^2 dk/w, with k = e^x
            F = 1/s
            def f(x):
                k = np.exp(x); w = np.hypot(k, np.sqrt(s)); d = D(w, k)
                return k**3/w*2*F*F/(np.sqrt(d*d + F*F) + d)
            b = np.log(s)/2
            return 2*np.pi*sum(quad(f, lo, hi, limit=200)[0] for lo, hi in ((-12, -3), (-3, 0), (0, 3), (3, b + 3), (b + 3, b + 20)))
        tot = lambda m: quad(lambda x: np.exp(x)*np.exp(2*x)*inner(np.exp(x)), np.log(4), np.log(m), limit=500)[0]
        print(f"   drag {name:20}: s = 5: {inner(5.):.4f};  total to smax = 1e2, 1e4, 1e6, 1e8, 1e12:", *(f"{tot(m):.4f}" for m in (1e2, 1e4, 1e6, 1e8, 1e12)))

def tail():
    # <0|[S(x),S(y)] between one-particle packets = W(x-y) (f(x)* g(y) - f(y)* g(x)). W and dW/dr at equal times:
    W = lambda r: k1(r)/(4*np.pi**2*r)
    W2 = lambda r: quad(lambda p: p*np.sin(p*r)/np.sqrt(p*p + 1)*np.exp(-(p/60)**2), 0, 400, limit=4000)[0]/(4*np.pi**2*r)
    print("4. Equal-time Wightman function, Bessel form against a direct integral:", *(f"r={r}: {W(r):.3e}/{W2(r):.3e}" for r in (1., 2., 4.)))
    print("   -d ln W/dr at r = 5, 20, 80 (1 means exp(-mr)):", *(f"{-(np.log(W(r+.01)) - np.log(W(r-.01)))/.02:.3f}" for r in (5., 20., 80.)))
    f = lambda e: 2*np.pi*np.sqrt(e*e - 1)/(2*(e - 1)*(1 + 2*(e - 1))**2)
    print(f"   kick rate x energy at rest: {quad(f, 1, 2)[0] + quad(f, 2, np.inf)[0]:.4f} (theirs 5.3695)")

def spikes():
    # patches A_n = boosts of one patch. K1, K2 are free (spikes allowed), c = |F|(A), D = drag on A: c^2 <= K2 (sqrt K1 + sqrt(K1+2D))^2
    c, D = 1., 3.
    for n in (10, 100, 1000):
        k1_ = 1/(1. + np.arange(n))**2                                   # source noise with a finite sum
        k2_ = c*c/(np.sqrt(k1_) + np.sqrt(k1_ + 2*D))**2
        print(f"5. {n} boosted patches: source sum {k1_.sum():.2f}, receiver sum {k2_.sum():.1f}, floor per patch {np.hypot(D, c) - D:.3f}")

receiver(); runaway(); totals(); tail(); spikes()
