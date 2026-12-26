"""How much noise-made gravitational-wave energy can today's expansion history hide?

Data: DESI DR2 BAO (2503.14738, Table of D_V, D_M, D_H) and the compressed CMB prior
on (theta*, omega_b, omega_bc) from the same paper's appendix.
Two ways for the waves to gravitate, because the noise breaks energy conservation:
 A "constraint": 3H^2 = 8 pi G (rho_m + rho_GW + ...). The waves simply add energy.
 B "spatial":    the ij equation holds on average, with pressure rho_GW/3. Then the
                 Bianchi identity gives d(rho_S a^3)/dt = -H rho_GW a^3, and rho_S < 0."""
import os, csv
import numpy as np
from cosmo import C, ONU1, OGAM, H as HREF

OGH2 = 2.473e-5; ONH2 = ONU1 * HREF**2
ckms = C / 1e3
# z, value, error; D_V/r_d for the first, then (D_M, D_H, errors, correlation)
BGS = (0.295, 7.942, 0.075)
B2 = [(0.510, 13.588, .167, 21.863, .425, -.459), (0.706, 17.351, .177, 19.455, .330, -.404),
      (0.934, 21.576, .152, 17.641, .193, -.416), (1.321, 27.601, .318, 14.176, .221, -.434),
      (1.484, 30.512, .760, 12.817, .516, -.500), (2.330, 38.988, .531, 8.632, .101, -.431)]
MU = np.array([0.01041, 0.02223, 0.14208])
COV = 1e-9 * np.array([[.006621, .12444, -1.1929], [.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]])
ICOV = np.linalg.inv(COV)
N = np.linspace(np.log(1e-9), 0, 6001); A = np.exp(N); dN = N[1] - N[0]
MNU = 0.06 / 93.14          # one massive neutrino, density today


def ct(y):
    o = np.empty_like(y); o[0] = 0; o[1:] = np.cumsum(.5*(y[1:]+y[:-1]))*dN; return o


def background(h, ob, obc, q, closure):
    onu = 2.046*ONH2 + ONH2*np.sqrt(1 + (MNU/ONH2*A)**2)   # smooth massive species
    fixed = (obc*A + OGH2 + onu)/h**2/A**4
    X = 0*A; g = 0*A
    for _ in range(1 if q == 0 else 25):
        ol = 1 - fixed[-1] - X[-1]
        E2 = fixed + ol + X
        if E2.min() <= 0: return None
        E = np.sqrt(E2)
        g = q*ct(A**4/E)/A**4
        Xn = g if closure == "A" else -ct(g*A**3)/A**3
        if np.max(np.abs(Xn-X)) < 1e-8: X = Xn; break
        X = Xn
    return E, g[-1], ol


def zstar(ob, om):          # Hu and Sugiyama fit
    g1 = .0783*ob**-.238/(1+39.5*ob**.763); g2 = .560/(1+21.1*ob**1.81)
    return 1048*(1+.00124*ob**-.738)*(1+g1*om**g2)


# The Hu-Sugiyama fit is good to about 0.1% in theta*, four times the error bar. CAL makes the
# prior's central densities give theta* = 0.01041 at h = 0.6735, the usual Planck value.
CAL = 1.0


def theta_star(h, ob, obc, dc, E):
    zs = zstar(ob, obc); Ns = -np.log(1+zs); H0 = 100*h
    cs = ckms/np.sqrt(3*(1+.75*ob/OGH2*A))
    rs = np.interp(Ns, N, ct(cs/(A*E))/H0) + ckms/np.sqrt(3)*A[0]/(H0*np.sqrt(E[0]**2*A[0]**4))
    return CAL*rs/np.interp(Ns, N, dc)


def distances(p, closure):
    b = background(*p, closure); E = b[0]; dc = ct(1/(A*E))*ckms/(100*p[0])
    return b, dc[-1]-dc


_p = (.6735, .02223, .14208, 0)
_b, _dc = distances(_p, "A"); CAL = 0.01041/theta_star(*_p[:3], _dc, _b[0])


def chi2(p, closure="A", parts=False, vec=False):
    h, ob, obc, q = p
    if q < 0 or not .3 < h < 1.2 or ob <= 0 or obc <= ob: return 1e9
    b = background(h, ob, obc, q, closure)
    if b is None or b[2] < -5: return np.full(16, 1e3) if vec else 1e9
    E = b[0]; H0 = 100*h
    dc = ct(1/(A*E))*ckms/H0; dc = dc[-1]-dc                       # comoving distance
    th = theta_star(h, ob, obc, dc, E)
    d = np.array([th, ob, obc]) - MU
    c = d @ ICOV @ d
    rd = 147.05*(ob/.02236)**-.13*(obc/.1432)**-.23*(3.046/3.04)**-.1
    f = lambda z: (np.interp(-np.log(1+z), N, dc)/rd, ckms/H0/np.interp(-np.log(1+z), N, E)/rd)
    if vec:
        v = list(np.linalg.cholesky(ICOV).T @ d); m, hh = f(BGS[0])
        v.append(((BGS[0]*m*m*hh)**(1/3)-BGS[1])/BGS[2])
        for z, dm, sm, dh, sh, r in B2:
            m, hh = f(z); x = (m-dm)/sm; y = (hh-dh)/sh
            v += [x, (y-r*x)/np.sqrt(1-r*r)]
        return np.array(v)
    m, hh = f(BGS[0]); b1 = (((BGS[0]*m*m*hh)**(1/3)-BGS[1])/BGS[2])**2
    for z, dm, sm, dh, sh, r in B2:
        m, hh = f(z); x = (m-dm)/sm; y = (hh-dh)/sh
        b1 += (x*x - 2*r*x*y + y*y)/(1-r*r)
    return (c, b1) if parts else c + b1


def resid(p, closure):
    """Residual vector, so that least squares can be used."""
    h, ob, obc, q = p
    b = background(h, ob, obc, q, closure)
    if b is None: return np.full(16, 1e3)
    out = chi2(p, closure, vec=True)
    return out


def best(q, closure, x0=(.684, .0223, .1415)):
    from scipy.optimize import least_squares
    s = np.array([.01, 1e-4, 1e-3]); rs = []
    for k in (0, 1, -1):
        r = least_squares(lambda u: resid((*(np.array(x0)+u*s), q), closure), [k*.8, 0, 0],
                          diff_step=1e-3, x_scale=1.0)
        rs.append((2*r.cost, np.array(x0)+r.x*s))
    return min(rs, key=lambda t: t[0])


if __name__ == "__main__":
    c0, x0 = best(0, "A"); print("LCDM", c0, x0, chi2((*x0, 0), parts=True))
    print("LCDM Omega_m =", (x0[2] + MNU)/x0[0]**2, " DESI+CMB in 2503.14738: 0.303")
    rows = []
    for cl in "AB":
        for q in (0, .1, .2, .3, .5, .8, 1.2, 1.6, 2, 3, 4, 5):
            c, x = best(q, cl); r = background(*x, q, cl)[1]
            rows.append(dict(closure=cl, q=q, omega_gw_today="%.4f" % r, dchi2="%.2f" % (c-c0), h="%.4f" % x[0]))
            print(rows[-1], flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../fit.csv"), "w") as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)


def limit(closure, dchi=3.84):
    """Largest q with chi^2 within dchi of the best over q >= 0 (profile likelihood)."""
    qs = np.linspace(0, 1, 6); c = [best(q, closure)[0] for q in qs]; m = min(c)
    lo, hi = qs[int(np.argmin(c))], 8.
    while hi - lo > .02:
        mid = .5*(lo+hi)
        if best(mid, closure)[0] - m > dchi: hi = mid
        else: lo = mid
    return lo, m


if __name__ == "__main__":
    for cl in "AB":
        q, m = limit(cl); _, x = best(q, cl)
        print("closure", cl, "95% q <", round(q, 2), "Omega_GW today <", round(background(*x, q, cl)[1], 3), "best chi2", round(m, 2))
