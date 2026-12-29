"""D259 · 29 December 2026 · Claude Code agent, independent tester of P58 (polytrope part).

Adiabatic l=2 oscillations of polytropes with the full gravity perturbation. Units GM/R^3 = 1, R = 1.
Written from the textbook equations; tide_control.py was not opened or imported.

Method A  Rayleigh-Ritz on the energy functional in the displacement (xi_r, xi_h). Gives all modes, their
          overlap weights p_n with the tidal field grad(r^2 Y), and the static response.
Method B  Two-sided shooting on the fourth-order ODE (Unno et al. / Dziembowski variables). Shares only the
          Lane-Emden background with A. Checked on n=0, where Kelvin's omega^2 = 4/5 is exact.
"""
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, legder, legval, legint
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq

GAM, L = 5 / 3, 6.0
FROZEN = {1.5: 2.1420, 3.0: 7.826}


class Poly:
    """Lane-Emden background."""
    def __init__(s, n):
        s.n = n
        f = lambda x, y: [y[1], -max(y[0], 0) ** n - 2 * y[1] / x]
        e = 1e-3
        ev = lambda x, y: y[0]
        ev.terminal = True
        y0 = [1 - e**2 / 6 + n * e**4 / 120, -e / 3 + n * e**3 / 30]
        so = solve_ivp(f, [e, 20], y0, method="DOP853", rtol=1e-13, atol=1e-15, events=ev, dense_output=True)
        s.x1 = so.t_events[0][0]
        s.dt1 = so.y_events[0][0][1]
        s.sol, s.e = so.sol, e

    def th(s, x):
        z = np.atleast_1d(np.asarray(x, float)) * s.x1
        lo = z < s.e
        t, d = s.sol(np.clip(z, s.e, s.x1))
        t = np.where(lo, 1 - z**2 / 6, t)
        d = np.where(lo, -z / 3 + s.n * z**3 / 30, d)
        return np.maximum(t, 0), d

    def coef(s, x):
        """b = -dtheta/dlnx, U = dlnm/dlnr, c1 = x^3/m."""
        t, d = s.th(x)
        z = np.asarray(x) * s.x1
        q = np.where(z < s.e, 1 / 3 - s.n * z**2 / 30, -d / np.maximum(z, 1e-300))
        return t, q * z**2, t**s.n / q, (-s.dt1 / s.x1) / q


def ritz(P, M, nq=500, grav=True, GAM=GAM):
    n = P.n
    u, w = leggauss(nq)
    t = (u + 1) / 2                       # x = 1-(1-t)^2 makes theta^1.5 smooth at the surface
    x = 1 - (1 - t) ** 2
    wx = w / 2 * 2 * (1 - t)
    th, b, U, c1 = P.coef(x)
    m = x**3 / c1
    rho = U * m / x**3                    # 4 pi G rho
    g = m / x**2
    Pr = rho * g * x * th / ((n + 1) * b)  # from V = (n+1) b/theta
    rhox = -n * b / th * rho / x          # drho/dx
    # basis x*p_k(2x^2-1)
    s = 2 * x**2 - 1
    f = legvander(s, M - 1)
    df = np.array([legval(s, legder(np.eye(M)[k])) if k else 0 * s for k in range(M)]).T * 4 * x[:, None]
    Z = np.zeros_like(f)
    X = x[:, None]
    xr = np.hstack([X * f, Z])
    xh = np.hstack([Z, X * f])
    div = np.hstack([3 * f + X * df, -L * f])
    r_, g_, P_ = rho[:, None], g[:, None], Pr[:, None]
    pp = -GAM * P_ * div + r_ * g_ * xr                 # Eulerian pressure change
    rN2 = rho * g * (b / th) * (n - (n + 1) / GAM) / x   # rho N^2
    mass = xr.T @ (xr * (wx * rho * x**2)[:, None]) + L * xh.T @ (xh * (wx * rho * x**2)[:, None])
    K = pp.T @ (pp * (wx * x**2 / (GAM * Pr))[:, None]) + xr.T @ (xr * (wx * rN2 * x**2)[:, None])
    if grav:
        # H(r) = int_0^r rho' r^4 dr by spectral integration on the Legendre nodes
        rp = -r_ * div - rhox[:, None] * xr
        V = legvander(u, nq - 1)
        cf = (V.T * w) @ (rp * (x**4 * (1 - t))[:, None]) * ((2 * np.arange(nq) + 1) / 2)[:, None]
        ci = legint(cf, lbnd=-1, axis=0)
        H = legvander(u, nq) @ ci
        H1 = np.sum(ci, axis=0)
        K -= (2 / 5) * (0.5 * np.outer(H1, H1) + 2.5 * H.T @ (H * (wx / x**6)[:, None]))
    ov = (wx * rho * x**3) @ (2 * xr + L * xh)
    ww = np.sum(wx * rho * 10 * x**4)
    lam, vec = eigh((K + K.T) / 2, (mass + mass.T) / 2)
    return lam, (ov @ vec) ** 2 / ww, ww


class Shoot:
    def __init__(s, P, grav=True):
        s.P, s.grav = P, grav
        s.al = GAM * P.n / (P.n + 1) - 1                 # A*/Vg

    def rhs(s, x, y, w2):
        t, b, U, c1 = (float(np.ravel(v)[0]) for v in s.P.coef(x))
        Vg = (s.P.n + 1) * b / t / GAM
        y1, y2, y3, y4 = y
        S = Vg * (y1 - y2 + y3)
        d3 = (1 - U) * y3 + y4
        d4 = U * s.al * Vg * y1 + U * Vg * y2 + (L - U * Vg) * y3 - U * y4
        return np.array([S - 3 * y1 + L * y2 / (c1 * w2), c1 * w2 * y1 - s.al * S + (1 - U) * y2,
                         d3 * s.grav, d4 * s.grav]) / x

    def branch(s, w2, xm=0.6, eps=1e-4):
        k = [0, 1] if s.grav else [0]
        out, sols = [], []
        x0 = 2e-3
        c0 = float(s.P.coef(0.0)[3][0])
        for j in k:                                       # centre: y1 = 2 y2/(c1 w2), y4 = 2 y3
            y0 = [1, c0 * w2 / 2, 0, 0] if j == 0 else [0, 0, 1, 2]
            so = solve_ivp(s.rhs, [x0, xm], y0, args=(w2,), method="DOP853", rtol=1e-9, atol=1e-12, dense_output=True)
            out.append(so.y[:, -1]); sols.append(so.sol)
        _, b, U, c1 = (float(np.ravel(v)[0]) for v in s.P.coef(1.0))
        U = U if s.P.n == 0 else 0.0
        a = (s.P.n + 1) * b / GAM
        for j in k:                                       # surface: Lagrangian pressure change zero, 3 y3 + y4 + U y1 = 0
            y = np.array([1.0, 1, 0, -U]) if j == 0 else np.array([0.0, 1, 1, -3])
            y1, y2, y3, y4 = y
            R = -3 * y1 + L * y2 / w2 - w2 * y1 - (1 - U) * y2 + s.grav * ((1 - U) * y3 + y4)
            Q = -R / (b + a * (1 + s.al))
            S = a * Q
            # U Vg (al y1 + y2 - y3) -> -U S for n=0 (al=-1); it vanishes at the surface for n>1
            d = np.array([S - 3 * y1 + L * y2 / w2, w2 * y1 - s.al * S + (1 - U) * y2,
                          s.grav * ((1 - U) * y3 + y4), s.grav * (-U * S + L * y3 - U * y4)])
            so = solve_ivp(s.rhs, [1 - eps, xm], y - eps * d, args=(w2,), method="DOP853", rtol=1e-9, atol=1e-12, dense_output=True)
            out.append(so.y[:, -1]); sols.append(so.sol)
        A = np.array(out).T
        return (A if s.grav else A[:2]), sols

    def det(s, w2):
        return np.linalg.det(s.branch(w2)[0])

    def root(s, guess, h=2e-3):
        return brentq(s.det, guess * (1 - h), guess * (1 + h), xtol=1e-10)

    def weight(s, w2):
        A, sols = s.branch(w2)
        v = np.linalg.svd(A)[2][-1]
        k = len(v) // 2
        N = O = W = 0
        for lo, hi, ss, cc in [(2e-3, 0.6, sols[:k], v[:k]), (0.6, 1 - 1e-4, sols[k:], -v[k:])]:
            u, w = leggauss(120)
            x = lo + (hi - lo) * (u + 1) / 2
            w = w * (hi - lo) / 2
            y = sum(c * f(x) for c, f in zip(cc, ss))
            _, _, U, c1 = s.P.coef(x)
            rho = U / c1
            xr, xh = x * y[0], x * y[1] / (c1 * w2)
            N += np.sum(w * rho * x**2 * (xr**2 + L * xh**2))
            O += np.sum(w * rho * x**3 * (2 * xr + L * xh))
            W += np.sum(w * rho * 10 * x**4)
        return O**2 / N / W


def main():
    print("== Validation 1: n=0 full gravity, Kelvin f mode, exact 0.8")
    S0 = Shoot(Poly(0.0))
    print("  shooting omega^2 = %.8f" % S0.root(0.8, 0.03))
    lam, p, _ = ritz(Poly(1.0), 25, GAM=2.0)              # neutral n=1, as in Lai (arXiv:2103.06186) Table 1
    print("  n=1, Gamma1=2: ritz f mode %.5f (Lai 1.5055), I/lambda %.5f" % (
        lam[np.argmax(p)], 1 / np.sum(p[lam > 1e-3] / lam[lam > 1e-3])))
    r = Shoot(Poly(3.0)).root(15.26)
    print("  n=3 full gravity p1 (l=2): shooting omega %.6f, arXiv:astro-ph/0605503 at zero rotation 3.906874" % r**0.5)
    print("== Validation 2: Cowling frequencies against arXiv:1503.04273 Tables 2 and 3 (l=m=2)")
    lit = {1.5: dict(f=1.84930, p1=3.55537, p2=5.14850, p3=6.69114),
           3.0: dict(g3=1.35792, g2=1.70580, g1=2.29614, f=3.06379, p1=4.14666, p2=5.39097, p3=6.65382)}
    pol = {n: Poly(n) for n in (1.5, 3.0)}
    for n in pol:
        lam, p, _ = ritz(pol[n], 40, grav=False)
        om = np.sqrt(np.abs(lam))
        for k, v in lit[n].items():
            j = np.argmin(abs(om - v))
            print("  n=%.1f %-2s table %.5f ritz %.5f diff %+.1e" % (n, k, v, om[j], om[j] / v - 1))
    print("== Test: full gravity")
    ok = True
    for n in pol:
        P = pol[n]
        for M in (15, 25, 40):
            lam, p, ww = ritz(P, M)
            good = lam > (1e-6 if n == 1.5 else 1e-9)
            inv = np.sum(p[good] / lam[good])
            print("  n=%.1f M=%d sum p=%.8f (dropped %.1e, min lam %.1e)  1/<w^-2>=%.6f  <w^2>=%.6f" % (
                n, M, p[good].sum(), p[~good].sum(), lam.min(), 1 / inv, np.sum(p * lam)))
        fz = FROZEN[n]
        d = 1 / inv / fz - 1
        ok &= abs(d) < 0.01
        print("  frozen %.4f, difference %+.2e -> %s" % (fz, d, "PASS" if abs(d) < 0.01 else "FAIL"))
        lam_, p_ = lam[good], p[good]
        cut = p_ > 1e-7
        sh = Shoot(P)
        big = np.argsort(p_)[::-1][:5 if n == 1.5 else 13]
        print("  modes (Ritz | shooting):")
        sp = sl = 0
        for j in sorted(big, key=lambda j: lam_[j]):
            r = sh.root(lam_[j])
            q = sh.weight(r)
            sp += q; sl += q / r
            print("    w2=%.6f p=%.3e | w2=%.6f p=%.3e" % (lam_[j], p_[j], r, q))
        print("    shooting partial sums: sum p=%.6f, 1/sum(p/w2)=%.5f (upper bound on 1/<w^-2>)" % (sp, 1 / sl))
        jf = np.argmax(p_)
        if n == 1.5:
            print("  n=1.5 fundamental w2=%.5f <= 2.1420: %s" % (lam_[jf], "PASS" if lam_[jf] <= 2.1420 else "FAIL"))
        print("  I/MR^2=%.6f" % (ww / 10 * 2 / 3))
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
