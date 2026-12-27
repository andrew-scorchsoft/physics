"""Smallest mean delay T that keeps the vacuum's light below the measured sky.

Law:  F = F_Einstein * hh(w),  hh(w) = int h(t) exp(iwt) dt,  h >= 0, int h = 1, int t h = T (cosmic time).
At timelike P,  F2 = -(8 pi G/s) hh, so the least glow is G s * S(w) per d4P/(2pi)^4 with
        S(w) = |hh(w)| + Im hh(w).      (Im F > 0 is friction; S=0 needs hh = -i|hh|.)
Pairs with mass < mu = 1/L.  d4P = 4 pi k^2 dk dm^2/(2k), photon energies flat, so per 4-volume
        photons per unit wavenumber at E  =  l^2 mu^4/(8 pi^3)  int_E^inf S(k) dk .
Then add up since z = 1 and compare with the sky at every energy from 3 keV to 820 GeV (whole sky may be glow),
plus a cap on the total energy at higher energies (which cascades down to GeV light).

Minimising T is a convex (second-order cone) problem. Solved two ways:
  UPPER: h = positive mix of gamma densities (a real kernel that passes everywhere: enough delay)
  LOWER: h = any positive weights on a fine time grid, sky checked only over a limited band (any kernel needs this much)
"""
import numpy as np, cvxpy as cp, sys
hb, G, c, eV, Mpc = 1.054571817e-34, 6.67430e-11, 299792458., 1.602176634e-19, 3.0857e22
l2 = hb*G/c**3; hc = hb*c/eV
H0, Om = 67.4e3/Mpc, .315; H = lambda z: H0*np.sqrt(Om*(1+z)**3+1-Om)
ELL = 100*Mpc; WCAS = 5.8e-7
def obs(E):
    k = E/1e3
    if E < 1e8:
        e = 7.877*k**-.29*np.exp(-k/41.13) if k < 60 else .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05
        return e/k/1e3
    M = E/1e6; return .95e-7*(M/100)**-2.32*np.exp(-M/279e3)/1e6
zs = np.linspace(0, 1, 21); wz = np.full(21, 1/20.); wz[[0, -1]] /= 2
wz = wz*(1+zs)**-3*c/H(zs)                      # m of light travel, diluted; dE and dt factors cancel
def matrix(L, grid, Es, sky=1., tail_const=True):
    """rows: glow/sky at each E as a linear function of S on 'grid' (eV, increasing). S piecewise linear."""
    mu = 1/L; edge = hc*mu**2*ELL/2             # eV: pairs heavier in energy than this never finish forming
    C = l2/(8*np.pi**3)/hc                      # dk = dE/hc
    g = grid; n = len(g)
    f = np.clip(mu**4-(2*g/hc/ELL)**2, 0, None)*C
    A = np.zeros((len(Es), n))
    def cum(E):                                 # weights for int_E^inf f S dE, trapezium with partial first cell
        w = np.zeros(n)
        if E >= g[-1]: return w
        i = max(np.searchsorted(g, E, side='right')-1, 0)
        d = np.diff(g); w[i+1:-1] += d[i+1:]/2; w[i+2:] += d[i+1:]/2
        a = max(E, g[0]); r = g[i+1]-a; t = (a-g[i])/d[i]
        w[i] += r*(1-t)/2; w[i+1] += r*(1+t)/2
        return w*f
    for a, E in enumerate(Es):
        v = sum(wz[b]*cum(E*(1+zs[b])) for b in range(len(zs)))
        A[a] = v/hc*c/(4*np.pi)*1e-4/(obs(E)*sky)   # photons per cm2 s sr eV, over the sky
    # total energy, eV/cm3 today over cap: pair energy w, rate l2/(8pi3) k dk mu^4/2, times w
    d = np.zeros(n); d[1:] += np.diff(g)/2; d[:-1] += np.diff(g)/2
    en = d*f*g/hc*g/2*1e-6                      # dk * rate * k * pair energy, eV/m^4 -> eV/cm^3 per m
    en = en*(g > 1e12)                          # only pairs above 1 TeV: they cascade down to GeV light
    en = en*np.sum(wz/(1+zs))/(WCAS*sky)
    return A, en
def check():
    """cross-check against glow/scripts/sky.py numbers: 52 um cut at Lam gives 0.7 MeV"""
    from scipy.optimize import brentq
    for L in (52e-6, 40e-6, 10e-6, 1.):
        def ex(lE):
            Lam = np.exp(lE); g = np.geomspace(1e3, Lam, 1500); Es = np.geomspace(3e3, min(8.2e11, Lam*.999), 120)
            A, en = matrix(L, g, Es); return np.log(A.sum(1).max())
        print(f"  L={L:.1e} m: sharp cut-off energy allowed for Einstein's response (no delay) = {np.exp(brentq(ex, np.log(5e3), np.log(5e11))):.3e} eV")
def hhat(ws, n, tau): return np.exp(-n*np.log1p(-1j*ws*tau))
HB = hb/eV                                       # eV s
def S_of(h): return np.abs(h)+h.imag
def solve(L, w0, mode, sky=1., useIm=True, N=None):
    """w0: scale (eV). Work in units w/w0, T*w0."""
    if mode == 'lower':
        g = np.unique(np.r_[np.geomspace(min(3e3/w0, .01), .1, 25), np.linspace(.1, 12, 180)])
        t = np.linspace(0, 16, 500)
        B = np.exp(1j*np.outer(g, t)); means = t
    else:
        g = np.geomspace(min(3e3/w0, .01), 300, 250)
        ns, taus = [], []
        for n in ((3, 4, 5) if useIm and L < .5 else ()) + (6, 7, 8, 9, 11, 14, 18, 24, 32, 45, 64, 90, 130):
            for m in np.geomspace(.3, 20, 30): ns.append(n); taus.append(m/n)
        ns, taus = np.array(ns), np.array(taus)
        B = np.stack([hhat(g, n, a) for n, a in zip(ns, taus)], 1); means = ns*taus
    Es = np.geomspace(3e3, min(8.2e11, .9*w0*g[-1]), 70)
    A, en = matrix(L, g*w0, Es, sky)
    rows = np.vstack([A, en[None]]) if mode == 'upper' and en.sum() > 0 else A
    rows = rows[rows.sum(1) > 1]                # the rest can never be exceeded, since the average of S <= 2
    d = 1/(1+g**2.5)                            # scale: S_j = d_j Y_j, to keep the numbers of order one
    p = cp.Variable(B.shape[1], nonneg=True); Y = cp.Variable(len(g))
    Re, Im = (B.real/d[:, None])@p, (B.imag/d[:, None])@p
    rd = rows*d; nr = rd.max(1); lim = 1/nr; rd = rd/nr[:, None]
    cons = [cp.sum(p) == 1, cp.SOC(Y - int(useIm)*Im, cp.vstack([Re, Im]), axis=0),
            rd@Y <= lim]
    prob = cp.Problem(cp.Minimize(means@p), cons)
    prob.solve(solver=cp.CLARABEL, max_iter=400)
    out = {}
    if mode == 'lower':
        # weak duality, checked by hand: for ANY lam >= 0 and angles th, S >= cos(th) Re h + (1+sin(th)) Im h, so
        #   T >= min_t [ t + sum_j u_j (cos th_j cos w_j t + (1+sin th_j) sin w_j t) ] - sum lam*lim ,  u = lam.rd/d
        lam = np.maximum(cons[2].dual_value, 0); u = (lam@rd)/d
        th = np.angle(B@p.value) if useIm else np.angle(B@p.value)
        def bound(sc):
            tt = np.linspace(0, 400, 200001); K = tt.copy()
            for uu, w, a in zip(u*sc, g, th): K += uu*(np.cos(a)*np.cos(w*tt)+(int(useIm)+np.sin(a))*np.sin(w*tt))
            return K.min()-sc*lam@lim
        out['dual'] = max(bound(x) for x in (.9, .97, 1., 1.03))
    out['im'] = useIm
    out.update(T=means@p.value, status=prob.status, p=p.value, means=means, g=g)
    if mode == 'upper': out.update(ns=ns, taus=taus)
    return out
def verify(L, w0, r, sky=1.):
    """winning kernel on the full range up to the forming edge; stretch it in time by 'a' until it passes everywhere"""
    from scipy.optimize import brentq
    edge = hc/L**2*ELL/2; g = np.geomspace(1e3, edge, 4000)
    keep = r['p'] > 1e-9; P = r['p'][keep]/r['p'][keep].sum(); n = r['ns'][keep]; ta = r['taus'][keep]
    Es = np.geomspace(3e3, 8.2e11, 200); A, en = matrix(L, g, Es, sky)
    def worst(a):
        h = np.zeros(len(g), complex)
        for q, m, b in zip(P, n, ta): h += q*hhat(g/w0*a, m, b)
        S = np.maximum(np.abs(h)+int(r['im'])*h.imag, 1e-16*np.abs(h)); return max((A@S).max(), en@S)
    a = 1. if worst(1.) <= 1 else brentq(lambda x: np.log(worst(x)), 1, 30)
    return worst(1.), a, a*sum(P*n*ta)*HB/w0
def sharp(L, sk=1.):
    """energy at which Einstein's undelayed response must stop (sky, or TeV energy cap); inf if never"""
    from scipy.optimize import brentq
    top = hc/L**2*ELL/2*.999
    def ex(lE):
        Lam = np.exp(lE); g = np.geomspace(1e3, Lam, 1500); Es = np.geomspace(3e3, min(8.2e11, Lam*.999), 80)
        A, en = matrix(L, g, Es, sk); return np.log(max(A.sum(1).max(), en.sum()))
    return np.exp(brentq(ex, np.log(5e3), np.log(top))) if ex(np.log(top)) > 0 else np.inf
if __name__ == "__main__":
    print("check of the sky code (glow/scripts/sky.py gives 0.7 MeV at 52 um, 80 GeV at 1 m):"); check()
    def report(L, sk, im):
        w0 = sharp(L, sk)
        if w0 == np.inf: print(f"L={L:g} m sky x{sk:g}: no delay needed"); return
        u = solve(L, w0, 'upper', sk, im); q = verify(L, w0, u, sk)
        tag = f"L={L:g} m, sky x{sk:g}, { {1: 'S=|h|+Im h', 0: 'S=|h| only', -1: 'S=|h|-Im h (wrong sign, as a test)'}[int(im)]}, sharp cut {w0:.2e} eV"
        if im == 1 and L <= 1:
            lo = solve(L, w0, 'lower', sk, im)
            print(f"{tag}: T_min > {lo['dual']*HB/w0:.3e} s (dual certificate), solver {lo['T']*HB/w0:.3e};", end=' ')
        else: print(f"{tag}:", end=' ')
        print(f"kernel that passes everywhere has T = {q[2]:.3e} s (T w0/hbar = {q[2]*w0/HB:.2f}; glow/sky before stretching {q[0]:.2f}, stretched x{q[1]:.3f})", flush=True)
    for L in (40e-6, 10e-6, 1.):
        for sk, im in ((1., True), (10., True), (1., False), (1., -1)): report(L, sk, im)
    print("longer trusted lengths (100 Mpc forming length):")
    for L in (3., 10., 20., 30., 50., 65., 80.): report(L, 1., True)
