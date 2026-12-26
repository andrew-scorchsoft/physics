"""Independent check of the line widths: Hawking quanta per unit time from a spinning hole.

Solves Teukolsky's radial equation from the horizon outwards for spins 1/2, 1 and 2, with none of
the code in hawking_check.py. Units G = c = hbar = M = 1. Width = quanta emitted per unit time, the
definition in arXiv:2007.13761. Then "width over spacing" = crit/alpha with crit = 8 pi width/kappa.
"""
import sys
import numpy as np

S_OF = {"neutrino": 0.5, "photon": 1.0, "graviton": 2.0}
SPIN = 0.6725


def eigen(s, l, m, c, n=14):
    """Teukolsky's angular eigenvalue A, from a matrix in spherical harmonics."""
    lo = max(abs(m), s); L = lo + np.arange(n)
    x = np.diag(-m*s/(L*(L + 1)))
    up = np.sqrt(((L[1:]**2 - m*m)*(L[1:]**2 - s*s))/(4*L[1:]**2 - 1))/L[1:]
    x = x + np.diag(up, 1) + np.diag(up, -1)
    H = np.diag(L*(L + 1) - s*(s + 1)) - c*c*(x @ x) + 2*c*s*x
    return np.linalg.eigvalsh(H)[int(round(l - lo))]


def greybody(a, s, l, m, w, steps=5000, far=60.0):
    """Transmission for an array of frequencies w. Negative where the wave is amplified.

    R = Delta^-s exp(-i int K/Delta) u turns the equation into
    Delta u'' + [2(1-s)(r-1) - 2iK] u' + [(4s-2) i w r - lam - 2s] u = 0, with u = 1 on the horizon."""
    q = np.sqrt(1 - a*a); rp, rm = 1 + q, 1 - q
    lam = np.array([eigen(s, l, m, a*x) for x in w]) + (a*w)**2 - 2*a*m*w
    # series at the horizon in d = r - rp
    d0 = 0.02*2*q; Kp = (rp*rp + a*a)*w - a*m
    c = [np.ones_like(w, dtype=complex)]
    for n in range(16):
        # Delta = d^2 + 2q d ; first-order coefficient = P0 + P1 d + P2 d^2 ; last = Q0 + Q1 d
        P0 = 2*(1 - s)*q - 2j*Kp; P1 = 2*(1 - s) - 4j*w*rp; P2 = -2j*w
        Q0 = (4*s - 2)*1j*w*rp - lam - 2*s; Q1 = (4*s - 2)*1j*w
        rhs = (n*(n - 1) + P1*n + Q0)*c[n]
        if n: rhs = rhs + (P2*(n - 1) + Q1)*c[n - 1]
        c.append(-rhs/((n + 1)*(2*q*n + P0)))
    d = np.full_like(w, d0); u = sum(ci*d0**i for i, ci in enumerate(c))
    v = sum(i*ci*d0**(i - 1) for i, ci in enumerate(c) if i)
    b = 0.6; dend = far*(1 + l*l/8)/w; t0 = np.log(d0) + w*d0/b; h = (np.log(dend) + w*dend/b - t0)/steps

    def f(d, u, v):
        g = d/(1 + w*d/b); r = rp + d; D = d*(d + 2*q); K = (r*r + a*a)*w - a*m
        return g, g*v, -g*((2*(1 - s)*(r - 1) - 2j*K)*v + ((4*s - 2)*1j*w*r - lam - 2*s)*u)/D
    for _ in range(steps):
        k1 = f(d, u, v); k2 = f(*(z + h/2*k for z, k in zip((d, u, v), k1)))
        k3 = f(*(z + h/2*k for z, k in zip((d, u, v), k2))); k4 = f(*(z + h*k for z, k in zip((d, u, v), k3)))
        d, u, v = (z + h/6*(p + 2*x + 2*y + e) for z, p, x, y, e in zip((d, u, v), k1, k2, k3, k4))
    r = rp + d; D = d*(d + 2*q); K = (r*r + a*a)*w - a*m
    # ingoing wave at infinity: r^(2s-1) (1 + e1/r + ...), by matching powers of r
    p = 2*s - 1; e = [np.ones_like(w, dtype=complex)]
    B1 = 2*(1 - s); C0 = -2j*(a*a*w - a*m) - 2*(1 - s)
    for n in range(1, 13):
        j = p - n + 1; x = (j*(j - 1) + B1*j - lam - 2*s)*e[n - 1]
        if n > 1: j = p - n + 2; x = x + (-2*j*(j - 1) + C0*j)*e[n - 2]
        if n > 2: j = p - n + 3; x = x + a*a*j*(j - 1)*e[n - 3]
        e.append(-x/(2j*w*n))
    I = sum(ei*r**(p - i) for i, ei in enumerate(e)); dI = sum((p - i)*ei*r**(p - i - 1) for i, ei in enumerate(e))
    o = -1/r + 2j*K/D                      # log slope of the outgoing part
    Z = (v - o*u)/(dI - o*I)
    f2 = {0.5: 1.0, 1.0: w/Kp, 2.0: w**3/(Kp*(q*q + Kp*Kp))}[s]
    return f2/abs(Z)**2


def emission(a, name, extra=3, nw=44, steps=5000):
    """Quanta, energy and spin emitted per unit time by one field with two states of polarisation."""
    s = S_OF[name]; q = np.sqrt(1 - a*a); T = q/(4*np.pi*(1 + q)); Om = a/(2*(1 + q))
    out = np.zeros(3); by_l = {}; lines = []
    for i in range(extra + 1):
        l = s + i; tot = 0
        for m in np.arange(-l, l + 1):
            top = max(m*Om, 0) + (12 + 4*l)*T
            x, g = np.polynomial.legendre.leggauss(nw)
            cuts = [1e-4, m*Om, top] if m*Om > 1e-3 else [1e-4, top]
            w = np.concatenate([(y1 - y0)/2*x + (y0 + y1)/2 for y0, y1 in zip(cuts, cuts[1:])])
            g = np.concatenate([(y1 - y0)/2*g for y0, y1 in zip(cuts, cuts[1:])])
            gb = greybody(a, s, l, m, w, steps)
            n = 2*gb/(np.exp((w - m*Om)/T) + (1 if s == .5 else -1))/(2*np.pi)
            out += [np.sum(g*n), np.sum(g*n*w), np.sum(g*n*m)]; tot += np.sum(g*n)
        by_l[l] = tot
    return out, by_l


def fit(a): return 0.0842 + 0.2605*a**2 + 0.0320*np.exp(5.3422*a**3)
def kappa(a): q = np.sqrt(1 - a*a); return q/(2*(1 + q))


def main(spins):
    base = None
    for a in spins:
        r = {k: emission(a, k) for k in S_OF}
        for k, (v, by) in r.items():
            print(f"  a={a} {k:9s} quanta {v[0]:.4e} energy {v[1]:.4e} spin {v[2]:.4e} by l", {float(x): float(f"{y:.2e}") for x, y in by.items()})
        c = {k: 8*np.pi*v[0][0]/kappa(a) for k, v in r.items()}; pg = c["photon"] + c["graviton"]
        for fam in range(4):
            x = pg + fam*c["neutrino"]
            print(f"  a={a} families={fam} crit={x:.4f} ratio to 2007.13761 fit={x/fit(a):.3f}  4 ln 2: width/spacing={x/(4*np.log(2)):.4f} return={np.exp(-2*np.pi*x/(4*np.log(2))):.3f}")
        f_, J = (sum(r[k][0][i] for k in ("photon", "graviton")) for i in (1, 2)); q = np.sqrt(1 - a*a)
        shrink = (1 + q)/2*((J/a)*(1 - 1/q) + 2*f_/q) if a else 2*f_    # area loss, 1909.01254 eq. 18
        if a == 0: base = shrink
        elif base:
            F = shrink/base*kappa(0)/kappa(a)
            print(f"  a={a} F(a) of 1909.01254, photons and gravitons: {F:.3f}; 4 ln 2 width/spacing with it: {9*np.pi*F/20/(4*np.log(2))**2:.3f}")


if __name__ == "__main__":
    main([float(x) for x in sys.argv[1:]] or [0.0, SPIN])
