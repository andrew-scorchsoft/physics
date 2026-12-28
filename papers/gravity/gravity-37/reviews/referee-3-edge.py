"""Referee 3: the edge. Needs numpy, scipy and mpmath, a few seconds.
1. Lemma 2 in flat space without Lemma 2: exact areas and four-volumes of dented and time-shifted spheres.
2. The variance G(lambda+16)/(6 pi mu^2) of the edge's place in the vacuum, from exact integrals."""
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre
from mpmath import mp, mpf, gamma, quad, besselj, pi, inf

print("== 1. Second-order cost of moving the flat edge, (E - E_round)/(4 pi eps^2) with E = A - 3 V4, R = 1")
def cost(l, kind, eps, nr=60, nc=60, na=1601):
    """edge at r = 1 + eps X, t = eps tau with X or tau equal to P_l(cos). Future boundary: T+ = min over the edge of tau + distance."""
    P = Legendre.basis(l); dP = P.deriv()
    X = (lambda c: eps*P(c)) if kind == "out" else (lambda c: 0*c)
    tau = (lambda c: 0*c) if kind == "out" else (lambda c: eps*P(c))
    dX = (lambda c: -eps*np.sqrt(1-c*c)*dP(c)) if kind == "out" else (lambda c: 0*c)
    dt = (lambda c: 0*c) if kind == "out" else (lambda c: -eps*np.sqrt(1-c*c)*dP(c))
    c, w = leggauss(200)
    r = 1+X(c); A = 2*np.pi*np.sum(w*r*np.sqrt(r*r + dX(c)**2 - dt(c)**2))
    c, wc = leggauss(nc); s, ws = leggauss(nr); s = (s+1)/2; ws = ws/2
    a = np.linspace(-np.pi, np.pi, na); h = a[1]-a[0]
    ra, ta = 1+X(np.cos(a)), tau(np.cos(a))
    V = 0
    for ci, wi in zip(c, wc):
        th = np.arccos(ci); rm = 1+X(np.array(ci))
        rr = rm*s
        for sign in (1, -1):                       # past boundary by time reversal
            g = sign*ta[None, :] + np.sqrt(ra[None, :]**2 + rr[:, None]**2 - 2*ra[None, :]*rr[:, None]*np.cos(a[None, :]-th))
            j = np.argmin(g[:, 1:-1], axis=1)+1; k = np.arange(len(rr))
            # refine with Newton on the smooth function
            ang = a[j]
            f = lambda x: sign*tau(np.cos(x)) + np.sqrt((1+X(np.cos(x)))**2 + rr**2 - 2*(1+X(np.cos(x)))*rr*np.cos(x-th))
            for _ in range(4):
                d = 1e-4; f0, fp, fm = f(ang), f(ang+d), f(ang-d)
                curv = (fp-2*f0+fm)/d**2
                st = np.where(np.abs(curv) > 1e-6, -(fp-fm)/(2*d)/np.where(np.abs(curv) > 1e-6, curv, 1), 0)
                new = ang+np.clip(st, -h, h); ang = np.where(f(new) < f0, new, ang)
            V += 2*np.pi*wi*np.sum(ws*rm*rr**2*f(ang))
    return (A-3*V)/(4*np.pi)
for l in (2, 3, 4):
    mu = l*(l+1)-2; norm = 1/(2*l+1)
    for kind, want in (("out", mu*norm), ("time", 0.0)):
        e = 0.01; base = cost(l, kind, 0.0)
        got = (cost(l, kind, e)+cost(l, kind, -e)-2*base)/(2*e*e)
        print("  l = %d  %-4s  %8.4f   Lemma 2 says %8.4f" % (l, kind, got, want))

print("== 2. Variance of the edge's outward shift, one electric mode with <Y^2> = 1, units of G")
mp.dps = 30
def I(a, b, s):   # int_0^oo J_a J_b t^-s dt, exact
    a, b, s = map(mpf, (a, b, s))
    return gamma(s)*gamma((a+b-s+1)/2)/(2**s*gamma((b-a+s+1)/2)*gamma((a+b+s+1)/2)*gamma((a-b+s+1)/2))
for l in (2, 3, 7, 40, 300):
    lam = l*(l+1); mu = lam-2; v = l+mpf(1)/2
    # p = sum_k sqrt(4 G lam mu)/k^2 (field), field modes sqrt(2/pi) k r j_l(kr)/sqrt(2k); X = -(p'+p/R)/(2 R mu)
    # 2 j + k j' = (l+2) j - k j_(l+1), with j_l = sqrt(pi/2k) J_v
    S = pi/2*((l+2)**2*I(v, v, 4) - 2*(l+2)*I(v, v+1, 3) + I(v+1, v+1, 2))
    print("  l = %3d  from the integral %s   G(lam+16)/(6 pi mu^2) %s" % (l, mp.nstr(lam/(pi*mu)*S, 12), mp.nstr((lam+16)/(6*pi*mpf(mu)**2), 12)))
