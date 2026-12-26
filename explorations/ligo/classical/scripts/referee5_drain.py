"""Referee 5: can the linear theory drain the heat?

Written before opening the authors' own scripts.  Sources: action (6) and (7)
of arXiv:2605.05375, linearised, with weight
  exp[-1/2 (G[h]-kT).Dinv.(G[h]-kT) - k^2/8 dT.Dinv.dT + (i/2) h.dT],
k = 8 pi G, T the average and dT the difference of the two matter histories.

1. Integrates out all ten components of h at random momenta.  For conserved
   matter the response is the one of linearised general relativity, with no
   alpha or beta in it, and nothing else is left over.
2. Rebuilds the published dust kernel (matter at rest, so not conserved), and
   gets the drag it implies, by contour and by direct integration.
3. Puts numbers on the drag, and on every other term dropped by the paper.
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad

G, c, hbar, kB = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23
eta = np.diag([-1., 1, 1, 1])
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
wt = np.array([1. if m == n else 2. for m, n in pairs])  # double count
low = np.array([eta[m, m] * eta[n, n] for m, n in pairs])


def vec(S):
    return np.array([S[m, n] for m, n in pairs])


def einstein_matrix(p):
    """10x10 matrix: h (lower indices) -> linearised G (lower indices)."""
    pu = eta @ p
    p2 = p @ pu
    E = np.zeros((10, 10))
    for a, (m, n) in enumerate(pairs):
        h = np.zeros((4, 4))
        h[m, n] = h[n, m] = 1
        ph = pu @ h
        tr = np.sum(np.diag(eta) * np.diag(h))
        Ric = .5 * (-np.outer(ph, p) - np.outer(p, ph) + np.outer(p, p) * tr + p2 * h)
        E[:, a] = vec(Ric - .5 * eta * np.sum(np.diag(eta) * np.diag(Ric)))
    return E


def dinv(al, be):
    tr = np.array([eta[m, n] for m, n in pairs]) * wt
    return al * np.diag(wt * low) - be * np.outer(tr, tr)


def conserved(p, rng):
    """random symmetric tensor (lower indices) with p^m T_mn = 0"""
    pu = eta @ p
    P = np.eye(4) - np.outer(p, pu) / (p @ pu)
    S = rng.normal(size=(4, 4))
    return P @ (S + S.T) @ P.T


def part1():
    rng = np.random.default_rng(5)
    worst = [0, 0, 0]
    for _ in range(300):
        p = rng.normal(size=4)
        al = 10 ** rng.uniform(-1, 1)
        be = al * rng.uniform(-3, .33)
        E, D = einstein_matrix(p), dinv(al, be)
        T, dT = conserved(p, rng), conserved(p, rng)
        A = E.T @ D @ E
        Ai = np.linalg.pinv(A, rcond=1e-10)
        J = wt * low * vec(dT)                      # h.dT with indices raised
        resp = J @ Ai @ E.T @ D @ vec(T)            # coefficient of (i k/2) dT..T
        p2 = p @ eta @ p
        tr = lambda S: np.sum(np.diag(eta) * np.diag(S))
        gr = 2 / p2 * (np.sum(dT * (eta @ T @ eta)) - .5 * tr(dT) * tr(T))
        left = vec(T) @ D @ vec(T) - vec(T) @ D @ E @ Ai @ E.T @ D @ vec(T)
        worst[0] = max(worst[0], abs(resp / gr - 1))
        worst[1] = max(worst[1], abs(left) / np.linalg.norm(D) / np.sum(T**2))
        # noise kernel against P2/p^4 and P0/p^4
        th = eta - np.outer(p, p) / p2
        nk = J @ Ai @ J
        t = np.sum((eta @ th @ eta) * dT)
        full = np.sum(dT * (eta @ dT @ eta))
        want = 4 / al / p2**2 * (full - t * t / 3 + t * t / 3 / (4 * (1 - 3 * be / al)))
        worst[2] = max(worst[2], abs(nk / want - 1))
    print("1. conserved matter, 300 random momenta and (alpha, beta):")
    print(f"   response / GR response - 1        : {worst[0]:.1e}")
    print(f"   leftover (average history)^2 term : {worst[1]:.1e}")
    print(f"   noise / published 2-point fn - 1  : {worst[2]:.1e}")


def part2():
    a, b, k, w, K, rb, dr, ps, ph = sp.symbols("alpha beta k w K rho dr psi phi")
    # (n.n) and rest parts of G_ij in Newtonian gauge
    G00 = -2 * k**2 * ps - K * rb
    trans = -k**2 * (ph - ps) - 2 * w**2 * ps      # two of these
    longi = -2 * w**2 * ps
    tr = -G00 + 2 * trans + longi
    S = sp.Rational(1, 2) * (a * (G00**2 - 8 * w**2 * k**2 * ps**2 + 2 * trans**2 + longi**2) - b * tr**2)
    out = {}
    for name, src in (("phi", ph), ("phi-3psi (as printed)", ph - 3 * ps)):
        F = S + sp.I * dr * src
        sol = sp.solve([sp.diff(F, ps), sp.diff(F, ph)], [ps, ph], dict=True)[0]
        R = sp.expand(sp.together(F.subs(sol)))
        out[name] = sp.factor(R.coeff(dr, 1).coeff(rb, 1) / sp.I)
    print("2. response for matter at rest, coefficient of i dr K rho:")
    for n, e in out.items():
        print(f"   coupling {n}: {sp.factor(e / K)};  slow limit {sp.simplify((e / K).subs(w, 0))}")
    pub = -((a - 3 * b) * k**2 + (a - b) * w**2) / ((a - 3 * b) * (k**2 - w**2)**2)
    mine = out["phi-3psi (as printed)"] / K
    # my potential has the opposite sign convention, so compare up to a sign
    print("   same as the published kernel, up to sign convention:", sp.simplify(mine + pub) == 0)


def drag_factor(r, eps=None):
    """Im of int_0^inf k^4 (k^2+r)/(k^2-1)^2, w = 1: contour, or direct."""
    if eps is None:
        return np.pi * (5 + 3 * r) / 4
    z = 1 + 1j * eps
    f = lambda k: (k**4 * (k * k + r * z * z) / (k * k - z * z)**2).imag
    # imaginary part at large k is O(eps), linear in the cut-off; subtract it
    L = 50.
    val = sum(quad(f, x, y, limit=800, epsabs=1e-8)[0]
              for x, y in ((0, .9), (.9, 1), (1, 1.1), (1.1, 3), (3, L)))
    return val - (4 + 2 * r) * eps * L


def part3():
    print("3. drag:")
    for r in (1 / 3, 1., 5 / 3, 10.):
        print(f"   r={r:5.2f} contour {drag_factor(r):.4f}  direct {drag_factor(r, 1e-3):.4f}")
    M, rho, om = 63.546 * 1.66054e-27, 8960., 2 * np.pi * 1e13
    ov = G * M * om**2 / c**3
    r = 5 / 3
    one = ov * (5 + 3 * r) / 3
    lam = c / om
    n = rho / M * lam**3
    print(f"   one copper atom at 1e13 Hz: {one:.1e} /s")
    print(f"   all atoms within a reduced wavelength in step (x{n:.1e}): {one * n:.1e} /s;"
          f" G rho/omega = {G * rho / om:.1e} /s")
    print(f"   fastest any gravity can act, sqrt(4 pi G rho) = {np.sqrt(4 * np.pi * G * rho):.1e} /s")
    kin = 1.5 * kB * .01 / M
    phon = 48e-6 * .01**4 / 4 / 63.546e-3
    for nm, P in (("LIGO", 584.), ("Pathfinder", 5.9e-9)):
        print(f"   {nm}: drag needed at 0.01 K, energy equal to full thermal motion: "
              f"{P / kin:.1e} /s; real lattice energy: {P / phon:.1e} /s")
    # beta close to alpha/3 raises the published (non-conserved) response by r
    x = 2.44e-67 / (3 * 1.0e-55)
    print(f"   Pathfinder allows x=(alpha-3beta)/alpha down to {x:.1e} at LIGO's cap:"
          f" r <= {(2 + x) / (3 * x):.1e}, drag <= {ov * n * (2 + x) / (3 * x):.1e} /s")
    print("4. other terms, relative to the 584 W/kg:")
    al = 1 / 2.44e-67
    a0 = 3e-10
    K = 8 * np.pi**2 * G**2 / c**3
    wd = 2 * np.pi * 1e13
    print(f"   T0i loss term (wrong sign), (omega a/c)^2 : {(wd * a0 / c)**2:.1e}")
    Sa = c**3 * 4 / al / (16 * np.pi * a0)             # two-sided trace, m^2 s^-3
    print(f"   heat from the field's own noise           : {Sa / 2:.1e} W/kg")
    eps = (K * al)**2 * hbar**2 * M**2 / (a0**6 * c**4)
    print(f"   leftover from kicks not conserving momentum: {eps:.1e},"
          f" x{a0 * wd**2 / (c * 2.2e-18):.0e} if remembered since the Big Bang")


part1()
part2()
part3()
