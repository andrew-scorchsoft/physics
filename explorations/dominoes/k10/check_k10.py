"""Checks for domino K10. Units: E = s^2/2, phi_s(l) = 4 K_{2is}(4 e^{-l/2}),
rho0(s) = s sinh(2 pi s)/(4 pi^2), so that int ds rho0 phi_s(l) phi_s(l') = delta(l-l').
A  size distribution mu(u; s1, s2) from 2501.02632 eq. 6.12, two ways
B  crunch law: slope of the winding sum against 2 g0 <1/u>
C  random spectra put into the same formula: ramp and plateau in the size u
"""
import numpy as np
from scipy.special import loggamma, gamma, hyp2f1
DO, BETA = 2.0, 10.0                      # observer weight, boundary length (each side)
h = 0.05; l = np.arange(-8, 160, h)
ds = 0.005; s = (np.arange(500) + .5) * ds
rho0 = lambda s: s*np.sinh(2*np.pi*s)/(4*np.pi**2)

def phi(sv):
    """4 K_{2is}(4e^{-l/2}), rows s, columns l."""
    sv = np.atleast_1d(sv); x = 4*np.exp(-l/2); out = np.zeros((len(sv), len(l)))
    near = l < 24
    t = np.arange(0, 22, 0.02); w = np.full(len(t), .02); w[0] = .01
    out[:, near] = 4*(np.cos(2*np.outer(sv, t))*w) @ np.exp(-np.outer(np.cosh(t), x[near]))
    lg = loggamma(2j*sv)[:, None]         # small-argument form, error O(x^2)
    out[:, ~near] = 4*np.real(np.exp(lg - 2j*sv[:, None]*np.log(x[~near]/2)))
    return out
P = phi(s)
def gam(D, a, b):
    z = sum(loggamma(D + 1j*(p*a + q*b)) for p in (1, -1) for q in (1, -1))
    return np.exp(z + (2 - 2*D)*np.log(2) - loggamma(2*D))

def mu_of_u(f1, f2, u):
    """mu(u) with boundary wavefunctions f1(l_i), f2(l_f): direct l-space integral of eq. 6.12."""
    L2 = 2*l[0] + h*np.arange(2*len(l)-1)                  # l_i + l_f
    n = 2*len(l)-1; nf = 2**int(np.ceil(np.log2(n)))
    C = np.fft.irfft(np.fft.rfft(P*f1, nf)*np.fft.rfft(P*f2, nf), nf)[:, :n]*h   # per s
    out = np.zeros(len(u))
    for i, uu in enumerate(u):
        ell = L2/2 - 2*np.log(np.sinh(uu/2))
        ok = (ell > l[0]) & (ell < l[-1])
        j = (ell[ok]-l[0])/h; k = np.minimum(j.astype(int), len(l)-2); fr = j-k
        # integrate over l_i+l_f; interpolate phi_s(l)^2 e^{-Do l}
        sq = (P[:, k]*(1-fr) + P[:, k+1]*fr)**2*np.exp(-DO*ell[ok])
        out[i] = np.sum((rho0(s)*ds) @ (C[:, ok]*sq))*h/np.tanh(uu/2)
    return out

def mu_mb(u, s1, s2, d=1.0):
    """Same thing from the Gamma-function formula (Mellin-Barnes)."""
    q = np.arange(-40, 40, .02); S = s[:, None]
    I = (rho0(S)*ds*gam(DO-d+1j*q, S, S)*gam((d-1j*q)/2, s1, S)*gam((d-1j*q)/2, S, s2)).sum(0)
    return np.array([np.real(np.sum(I*np.exp(2*(d-1j*q)*np.log(np.sinh(x/2))))*.02/(2*np.pi))/np.tanh(x/2) for x in u])

def Q(z, D):                              # Wightman function /(prefactor): G = Q_{D-1}(z - i0)/(2 pi)
    z = np.asarray(z, float); out = np.zeros(z.shape, complex); nu = D-1
    a = z > 1
    zz = z[a]; out[a] = np.sqrt(np.pi)*gamma(D)/(gamma(D+.5)*(2*zz)**D)*hyp2f1(D/2, D/2+.5, D+.5, 1/zz**2)
    b = ~a; x = z[b]                      # Ferrers functions built from their values at 0
    Pn = hyp2f1(-nu, nu+1, 1, (1-x)/2); Pm = hyp2f1(-nu, nu+1, 1, (1+x)/2)
    Qn = np.pi/2*(np.cos(nu*np.pi)*Pn - Pm)/np.sin(nu*np.pi)
    out[b] = Qn + 1j*np.pi/2*Pn
    return out/(2*np.pi)

import sys
part = sys.argv[1] if len(sys.argv) > 1 else "AB"      # "AB", or "C <members> <seed>"
if part == "C": BETA = 20.0
hb = (rho0(s)*np.exp(-BETA*s**2/2)*ds) @ P                # Hartle-Hawking wavefunction
N = np.sum(rho0(s)*np.exp(-BETA*s**2)*np.real(gam(DO, s, s)))*ds
if part == "AB":
    print("A  mu(u;s1,s2) by lengths / by Gamma functions / large-u cosine law")
    s1, s2 = .6, .75; p1, p2 = phi([s1, s2])
    A = np.real(gam(DO, s1, s1))
    uu = np.array([.5, 1, 2, 4, 8, 16.])
    d1 = mu_of_u(p1, p2, uu); d2 = mu_mb(uu, s1, s2)
    for a in zip(uu, d1, d2): print("   u=%5.1f  %.6e  %.6e" % a)
    sa, sb = .6, .61; pa, pb = phi([sa, sb]); up = np.arange(10, 121, 2.5); m = mu_of_u(pa, pb, up)
    amp = np.real(gam(DO, .605, .605))/(np.pi*rho0(.605))
    B = np.array([np.cos(up*(sb-sa)), np.sin(up*(sb-sa)), np.cos(up*(sa+sb)), np.sin(up*(sa+sb))]).T
    c, res, *_ = np.linalg.lstsq(B, m/amp, rcond=None)
    print("   u=10..120 fit of mu/amp on cos,sin u(s1-s2), cos,sin u(s1+s2):", np.round(c, 4), " worst residual %.1e (predicted first two: 1, 0)" % np.abs(B@c-m/amp).max())
    print("B  crunch law, disconnected (smooth) density")
    print("   min of wavefunction / max: %.1e" % (hb.min()/hb.max()))
    ug = np.concatenate([np.geomspace(.01, 1, 60), np.linspace(1, 40, 400)[1:]])
    mu0 = mu_of_u(hb, hb, ug)
    tz = np.trapezoid
    print("   int mu0 du / norm = %.5f, min mu0 = %.1e, small-u power %.2f (2Do-1=%.0f)" % (
        tz(mu0, ug)/N, mu0.min(), np.log(mu0[10]/mu0[0])/np.log(ug[10]/ug[0]), 2*DO-1))
    inv = tz(mu0/ug, ug)/N; print("   <1/u> = %.5f" % inv)
    for D in (0.7, 1.5):
        g0 = gamma(D/2)/(4*np.sqrt(np.pi)*gamma((D+1)/2))*1j*np.exp(1j*np.pi*(D-1)/2)
        print("   Delta=%.1f  g0 formula %s  direct %s" % (D, np.round(g0, 5), np.round(Q(np.array([1e-12]), D)[0], 5)))
        x = np.arange(.0005, 90, .001)                     # F = 2 int dx M(x) G(eps cosh x)
        M = sum(np.interp(x/n, ug, mu0, left=0, right=0)/n for n in range(1, 4000))/N
        F = []
        for L in (10, 20, 30, 40):
            F.append(2*np.sum(M*Q(2*np.exp(-L)*np.cosh(x), D))*.001)
        print("      F(L)=", np.round(F, 4)); print("      slope per unit L", np.round(np.diff(F)/10, 5), " 2 g0<1/u> =", np.round(2*g0*inv, 5))

if part == "C":
    print("C  discrete random spectra, e^S0 = 200, sine-kernel levels below s = 1, smooth above")
    rng = np.random.default_rng(int(sys.argv[3])); eS = 200.0
    fine = np.arange(0, 2.5, 1e-4); cum = eS*np.cumsum(rho0(fine))*1e-4
    ub = np.linspace(2, 118, 16); acc = np.zeros((0, 16)); diag = []
    n = 440
    for _ in range(int(sys.argv[2])):
        X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); e = np.linalg.eigvalsh((X+X.conj().T)/2)/np.sqrt(n); R = 2.0
        y = np.clip(e/R, -1, 1); c = n*(.5 + (y*np.sqrt(1-y*y)+np.arcsin(y))/np.pi)
        c = c[(c > n*.25) & (c < n*.75)] - n*.25          # unfolded levels, unit spacing
        c = c[c < cum[-1]]; lev = np.interp(c, cum, fine)
        lev = lev[lev < 1.0]
        f = (np.exp(-BETA*lev**2/2) @ phi(lev))/eS + ((rho0(s)*np.exp(-BETA*s**2/2)*ds)*(s > 1.0)) @ P
        diag.append(np.sum(np.exp(-BETA*lev**2)*np.real(gam(DO, lev, lev))/(np.pi*rho0(lev)))/eS**2/N)
        acc = np.vstack([acc, mu_of_u(f, f, ub)])
    dis = mu_of_u(hb, hb, ub)
    pred = np.array([np.sum(np.exp(-BETA*s**2)*np.real(gam(DO, s, s))/(np.pi*rho0(s))*np.minimum(v/2/np.pi, eS*rho0(s)))*ds for v in ub])/eS**2
    m, er = acc.mean(0)/N, acc.std(0)/N/np.sqrt(len(acc))
    print("     u    random spectra (error)      smooth part   ramp-plateau law")
    for a in zip(ub, m, er, dis/N, pred/N): print("   %5.0f  %.4f (%.4f)   %.2e   %.4f" % a)
    print("   mean over u>30: random %.4f  law %.4f" % (m[ub > 30].mean(), (pred/N)[ub > 30].mean()))
    late = acc[:, ub > 30].mean(1)/N; diag = np.array(diag); o = np.argsort(-diag)
    print("   member by member, late-u average against the diagonal (E_i=E_j) sum:")
    print("     five largest  late", np.round(late[o[:5]], 3), " diagonal", np.round(diag[o[:5]], 3))
    print("     totals        late %.3f  diagonal %.3f   correlation %.4f" % (late.sum(), diag.sum(), np.corrcoef(late, diag)[0, 1]))
