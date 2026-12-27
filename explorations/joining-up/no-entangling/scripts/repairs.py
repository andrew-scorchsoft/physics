"""The prover's own checks of the repairs made after REFEREE.md, blind/REPORT.md and SEARCH-FINAL.md.

1. The exact receiver inequality, on channels with a positive partial transpose, and its failure for a swap.
2. Drag kept exactly: w^5 runs away, w^(3/2)(1+k^2)^2 doesn't in its own frame. Both first-order totals are finite.
3. Two masses on springs: why drag raises the noise in Angeli's thesis (B.19), and how that fits Lemma 1.
4. Section 5.1 and frames: Poulin's decay rates, and the one-species energy shift that depends on time order.
"""
import numpy as np
from two_modes import gen, ok_pt
rng = np.random.default_rng(8)
dag = lambda a: a.conj().T

def receiver():
    d, lo, used, npt = 3, 9, 0, 0
    for _ in range(4000):
        n = rng.integers(1, 6); K = rng.normal(size=(n, d, d)) + 1j*rng.normal(size=(n, d, d)); q = rng.uniform(.3, 1)
        S = sum(dag(k)@k for k in K); w, U = np.linalg.eigh(S); K = K@(U@np.diag(w**-.5)@dag(U))
        E = lambda X: (1-q)*sum(dag(k)@X@k for k in K) + q*np.trace(X)*np.eye(d)/d     # Heisenberg picture, unital
        C = np.zeros((9, 9), complex)
        for i in range(3):
            for j in range(3):
                e = np.zeros((3, 3)); e[i, j] = 1; C += np.kron(e, E(e).T)
        X = rng.normal(size=(d, 1)) @ rng.normal(size=(1, d)) + 0j          # rank one: the hardest kind
        g = np.linalg.eigvalsh(E(dag(X)@X) - E(X)@dag(E(X)))[0]
        if np.linalg.eigvalsh(C)[0] >= 0: used += 1; lo = min(lo, g)
        else: npt += g < 0
    X = np.zeros((3, 3)); X[0, 1] = 1
    print(f"1. {used} random channels with a positive partial transpose: least eigenvalue of E*(X+X) - E*(X)E*(X)+ is {lo:+.4f}")
    print(f"   {npt} of the other {4000 - used} break it with one random X. A swap breaks it: {np.linalg.eigvalsh(X.T@X - X@X.T)[0]:+.0f}")

def drag():
    r = lambda e: np.roots([e, 0, 0, 1, 0, 1]).real.max()              # p = -iw:  p^2 + 1 + e p^5 = 0, growth is Re p > 0
    print("2. drag e w^5, growth rate over e^(-1/3)/2:", [round(float(r(e)/(e**(-1/3)/2)), 4) for e in (1e-3, 1e-6, 1e-9)])
    # p^2 + e p^1.5 + 1 with p = r exp(it), 0 < t <= pi/2: the imaginary part is a sum of non-negative terms, so there's no zero
    t = np.linspace(1e-6, np.pi/2, 2001)
    print("   drag e w^1.5: least of sin 1.5t on 0 < t <= pi/2 is", f"{np.sin(1.5*t).min():.1e} > 0, so no growing solution at any e or k")
    c = .01; a, wa = np.polynomial.legendre.leggauss(1200)
    for name, D in (("c w^5", lambda w, k: c*w**5), ("c w^1.5 (1+k^2)^2", lambda w, k: c*w**1.5*(1 + k*k)**2)):
        x = 25*(a + 1) + np.log(4); y = 24*a + 12                      # x = ln s, y = ln k
        s, k = np.exp(x)[:, None], np.exp(y)[None, :]; w = np.hypot(k, np.sqrt(s)); F = 1/s; d = D(w, k)
        f = s*s*s*2*np.pi*k**3/w*2*F*F/(np.hypot(d, F) + d)
        print(f"   {name:18} total of s^2 (G1+G2) over s > 4 m^2, all boosts: {25*24*(wa@f@wa):.1f}")

def springs():
    bad = 0
    for _ in range(4000):                                              # H = g x1 x2 = (g/2)(ab + a+b + h.c.)
        g, G1, G2, D1, D2 = rng.uniform(0, 2, 5)
        W, N = gen(0, G1, G1 + 2*D1, G2, G2 + 2*D2)
        H = g*np.kron([[0, 1], [1, 0]], np.diag([1., 0])); W = W + np.kron(np.eye(2), [[0, 1], [-1, 0]])@H
        pair = G1*G2 >= g*g/4                                          # both emit: the ground state is the bad input
        bad += (ok_pt(W, N) >= 0) and not pair
    print(f"3. x1 x2 coupling g, drag allowed: settings that pass the exact test but have G1 G2 < (g/2)^2: {bad} of 4000")
    print("   So the emission rates have a floor g/2 whatever the drag, and the total noise G + A = 2G + 2D goes up with drag.")
    F = 1.; print("   Lemma 1, real two-way F = 1: drag D, least G, total (G+A)/2:",
                  [(D, round(float(np.hypot(D, F) - D), 3), round(float(np.hypot(D, F)), 3)) for D in (0., 1., 3.)])

def frames():
    print("4. Decay rate x energy for one particle at k = 0, 1, 5 (a relativistic rate gives a constant)")
    E = [np.hypot(1, k) for k in (0, 1, 5)]
    print("   jumps phi-, phi+ (scalars), rate ~ 1/E:", [round(float(e/e), 3) for e in E], "  Poulin's pi-, pi+, rate ~ E:", [round(float(e*e), 3) for e in E])
    # 1+1 dimensions, noise on the shell Q^2 = 1: energy shift from  -(1/2) sgn(t) M(x-y) [S(x), S(y)]
    def shift(p, eps):
        Ep = np.hypot(1, p); tot = 0
        y = np.linspace(-16, 16, 6400001); dy = y[1] - y[0]
        for sg in (1, -1):
            q, w = sg*np.cosh(y), np.sinh(y); Ek = np.hypot(1, p + q); u = Ep + w - Ek
            tot += (u/(u*u + eps*eps)/(2*Ek)).sum()*dy
        return tot                                                     # this is E x shift; a scalar would be the same at every p
    print("   scattering-only kicks, time-ordered minus unordered: energy x energy shift at p = 0, 1, 3:",
          [round(float(shift(p, 1e-4)), 3) for p in (0, 1, 3)], " (halved smoothing:", [round(float(shift(p, 5e-5)), 3) for p in (0, 1, 3)], ")")

receiver(); drag(); springs(); frames()
