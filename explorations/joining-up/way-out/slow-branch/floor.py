"""Part 2.  How fast must something move before a dark-vacuum law can brake it?   Units hbar = c = 1, eV; lengths printed in metres.
Lower side (true for ANY allowed g): sky + |g| <= 1 give floors on h = 1-g at p = iM(gam, gam v), by a dual bound.
Upper side: explicit laws [1+aZ(c)]^-n1 [1+aZ(1)]^-n2, whose whole glow is put against the sky.
Pairs at order G, least noise: rate = G s f d4P/(2 pi)^4, f = |g|+Im g; two photons, flat in energy between (w-k)/2 and (w+k)/2.
Light made since z = 1, all of the measured sky allowed to be glow."""
import numpy as np
G = 1.220890e28**-2; HBC = 1.973269804e-7; CMS = 2.99792458e10; pi = np.pi
H0 = 67.4e5/3.0856776e24/CMS*HBC*100                         # eV
H = lambda z: H0*np.sqrt(.315*(1+z)**3+.685)
def sky(E, uv=True):   # photons /(cm2 s sr eV).  3 keV up: opened (astro-ph/9903492; 1410.3696 table 4 A).  Below: the rounded levels on the project's page, poorly known
    k = E/1e3
    if E >= 1e8: return .95e-13*(E/1e8)**-2.32*np.exp(-E/2.79e11)
    if E >= 6e4: return (.0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)/k/1e3
    if E >= 3e3: return 7.877*k**-.29*np.exp(-k/41.13)/k/1e3
    if not uv: return np.inf
    nw = np.exp(np.interp(np.log(E), np.log([1e-3, 1e-2, .1, 1, 3, 13, 100, 1000, 3000]), np.log([100, 20, 10, 20, 10, 10, 1, .5, .3])))   # nW/m2/sr
    return nw*1e-13/1.602177e-19/E**2
zn, zw = np.polynomial.legendre.leggauss(12); zn, zw = (zn+1)/2, zw/2
UN = (1/(HBC*100))**3*CMS/(4*pi)                              # eV^2 number density per eV -> /(cm2 s sr eV)
def K(E0, w, gam):
    """flux/sky per unit f, per dw dln(gam):  4 pi k^2 dk dw/(2 pi)^4 G s 2/k, k dk = s dln(gam) at fixed w"""
    s = (w/gam)**2; d = s/(2*(1+np.sqrt(np.maximum(1-gam**-2., 0))))/w*2   # w-k
    tot = 0
    for z, q in zip(zn, zw):
        E = E0*(1+z); tot = tot+q/((1+z)**3*H(z))*((E < w/2+(w-d)/2) & (E > d/2))
    return G*s*s/(2*pi**3)*tot*UN/sky(E0)
nW, nG = 240, 60
def dual(E0, gc, width, p, tau, M=0.):
    """floor on B where h(iM gam) (or T(gam), if M = 0) <= B tau(gam) for all gam"""
    lg = np.linspace(-width/2, width/2, nG+1); gm = gc*np.exp((lg[1:]+lg[:-1])/2); dg = lg[1]-lg[0]
    gm = gm[gm > 1.0001]
    if not len(gm): return 0.
    om = gm**-p; t = tau(gm); om = om/(om*t).sum()
    W = E0*np.geomspace(.5, 3e4, nW+1); w = np.sqrt(W[1:]*W[:-1])[:, None]; dw = np.diff(W)[:, None]; y = M*gm
    P = om*2/pi*(np.where(M > 0, y, 1)/(w*w+y*y))*dw; k = K(E0, w, gm)*dw*dg
    k = np.where((K(E0, w*1.02, gm) == 0) & False, 0, k)
    best = 0
    for m in om.sum()*np.geomspace(1e-14, 1e2, 80)/1.*(1 if M > 0 else 1/E0):
        a = m*k; v = np.where(P < a, P-P*P/(2*np.maximum(a, 1e-200)), a/2).sum()-m; best = max(best, v)
    return best
def floor(tau, M=0., Emin=3e3, gmax=1e14):
    best = (0, 0, 0)
    for E0 in np.geomspace(Emin, 5e9, 1+int(4*np.log10(5e9/Emin))):
        for gc in np.geomspace(1.2, gmax, 29):
            b = dual(E0, gc, 2.5, .5, tau, M)
            if b > best[0]: best = (b, E0, gc)
    b, E0, gc = best
    if b == 0: return best
    for wd in (1.5, 3, 5, 8):
        for p in (0, .5, 1):
            for e in E0*np.array([.6, 1, 1.6]):
                for g in gc*np.array([.5, 1, 2]):
                    b = dual(max(e, Emin), g, wd, p, tau, M)
                    if b > best[0]: best = (b, max(e, Emin), g)
    return best
lgU = np.linspace(0, np.log(1e13), 401); gU = np.exp((lgU[1:]+lgU[:-1])/2); E0U = np.geomspace(1., 1e11, 45); CACHE = []
def glow(c, a, n1, n2):
    """flux/sky at each photon energy, for the explicit law (sky includes the rough ultraviolet levels)"""
    if not CACHE:
        for E0 in E0U:
            W = E0*np.geomspace(1., 1e6, 301); w = np.sqrt(W[1:]*W[:-1])[:, None]; CACHE.append((w, K(E0, w, gU)*np.diff(W)[:, None]*(lgU[1]-lgU[0])))
    out = []
    for w, k in CACHE:
        gg = (1-1j*a*w*np.sqrt(1/c**2-1+gU**-2.))**-float(n1)*(1-1j*a*w/gU)**-float(n2); out.append(((np.abs(gg)+gg.imag)*k).sum())
    return np.array(out)
if __name__ == "__main__":
    mm = 1e-3/HBC; N = 4.5e-4*pi/2*1e-3
    print(f"Newton: 1/r^2 term below 4.5e-4 at 1 mm (68%) allows ell0 <= {N:.2e} m")
    print("A. NO drag at any speed below light.  Leading form: ell0 = T(0) >= gam T(gam).  Any gam up to 1e14")
    one = lambda g: 1/g
    for nm, Em in (("X-rays and gamma rays only", 3e3), ("with the rough ultraviolet levels", 5.)):
        b, e, g = floor(one, 0., Em); print(f"   {nm}: ell0 >= {b*HBC:.1e} m, from photons near {e:.0e} eV, gam near {g:.0e}, pair length {HBC*g/e:.0e} m", flush=True)
    print("B. The same at ONE length 1/M, exact, no leading form: 1 - g(0,M) >= floor; a 1/r^2 term at Newton's limit gives M*0.71 um")
    for L in (52e-6, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, .1, 1.):
        b, e, g = floor(lambda g: np.ones_like(g), HBC/L, 3e3); print(f"   1/M = {L:.1e} m: 1-g(0,M) >= {b:.2e}   (Newton-limit slope would be {N/L:.1e}; ratio {b/(N/L):.0f}); photons {e:.0e} eV, gam {g:.0e}", flush=True)
    print("D. As C, but exact at 1/M = 1 mm: 1-g(0,M) >= h(iM gam, iM gam v)/sqrt(1+gam^2(1/c^2-1)).  Newton-limit slope gives 7.1e-4 there")
    for gc in (10, 100, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8):
        b = floor(lambda g: np.sqrt(1+(g/gc)**2), HBC/1e-3, 3e3); print(f"   drag-free up to gam_c = {gc:.0e}: 1-g(0,1/mm) >= {b[0]:.1e}  (photons {b[1]:.0e} eV, gam {b[2]:.0e})", flush=True)
    print("C. NO drag below speed c: ell0 >= T(v)/sqrt(1/c^2-v^2) for every v.  And the least ell0 of explicit laws with this c")
    for gc in (None, 1.0005, 1.0483, 1.1547, 2.294, 7.09, 70.7, 1e3, 1e4, 1e5, 1e6):
        c = 3e-3 if gc is None else np.sqrt(1-gc**-2.)
        ic = 1/c**2-1; tau = lambda g: np.sqrt(ic+g**-2.)
        b = floor(tau, 0., 3e3); bu = floor(tau, 0., 5.); best = (9, 0, 0)
        for n1, n2 in ((8, 8), (8, 1), (5, .5), (3.5, .3)):
            lo, hi = np.log(1e-12/HBC), np.log(1e-3/HBC)
            for _ in range(16):
                mid = (lo+hi)/2
                if glow(c, np.exp(mid), n1, n2).max() < 1: hi = mid
                else: lo = mid
            if hi < np.log(.99e-3/HBC): best = min(best, (np.exp(hi)*HBC*(n1+n2), n1, n2))
        print(f"   c = {c:.4f} (1-c = {1-c:.1e}): any law ell0 >= {b[0]*HBC:.1e} m (X/gamma), {bu[0]*HBC:.1e} m (with UV) = {bu[0]*HBC*2/pi/1e-3:.0e} of Newton at 1 mm; explicit law ell0 = {best[0]:.1e} m (n = {best[1]},{best[2]}) {'fits Newton' if best[0] < N else 'too big'}", flush=True)
