"""How high may the clock cut-off be?  Glow of the escape law in light, order G, least noise N = |F|.

Rate per d^4P/(2pi)^4 = G s fac,  fac = |g| + Im g   (W = N - Im F with F_Einstein = -8 pi G/s at timelike p).
Photons of a pair are flat in energy between (w-k)/2 and (w+k)/2, so
   photons per volume, time and energy E:  j(E) = G/(4 pi^3) int_E^inf dw int_0^{4E(w-E)} ds s fac(s,w).
Accumulated since redshift 1 with no absorption, compared with the measured sky.
"""
import numpy as np, sys
from law import on_cut
MP = 1.220890e28; G = 1/MP**2; hbc = 1.973270e-7; c = 2.99792458e10
Mpc = 3.085678e22/hbc; H0 = 67.4e3/299792458/Mpc; Hz = lambda z: H0*np.sqrt(.315*(1+z)**3+.685)
trap = np.trapezoid
def fac(s, w, kap, tau, a): g = on_cut(s, w, kap, tau, a); return abs(g)+g.imag
def make_j(kap, tau, a, sharp=None):
    """returns j(E) in eV^3 (units hbar=c=1) by quadrature.  g factorises, so do s once."""
    from law import step
    sm = np.geomspace(1e-8*kap**2, 1e10*kap**2, 6000)
    gs = step(kap/(kap-1j*np.sqrt(sm)), a[0], a[1])
    cum = lambda y: np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2*np.diff(sm))])
    A, B, C = cum(sm*abs(gs)), cum(sm*gs.real), cum(sm*gs.imag)        # running integrals over s
    def j(E):
        if sharp:
            w = np.linspace(E, max(sharp, E), 60); return G/(4*np.pi**3)*trap(np.minimum(4*E*(w-E), kap**2)**2/2, w)
        w = E+np.geomspace(1e-6, 1e4, 500)*(E+1/tau); hi = 4*E*(w-E); h2 = step(1/(1-1j*w*tau), a[2], a[3])
        I = lambda Y: np.interp(hi, sm, Y)
        return G/(4*np.pi**3)*trap(I(A)*abs(h2)+I(B)*h2.imag+I(C)*h2.real, w)
    return j
def sky(E):
    k = E/1e3
    if E < 1e8:
        e = 7.877*k**-.29*np.exp(-k/41.13) if k < 60 else .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05
        return e/k/1e3
    return .95e-7*(E/1e8)**-2.32*np.exp(-E/279e9)/1e6
# background light below 3 keV: round upper values of nu I_nu (nW/m^2/sr). See PROOF.md section 5 for the source.
def nuI(E):
    x = np.log10([1e-3, 1e-2, .1, 1, 3, 13, 100, 1000, 3000]); y = np.log10([100., 20., 10., 20., 10., 10., 1., .5, .3])
    return 10**np.interp(np.log10(E), x, y)
def budget(E): return sky(E) if E > 3e3 else nuI(E)*1e-9*1e-4/1.602177e-19/E**2      # photons /cm2 s sr eV
def flux(j, E0):
    z = np.linspace(0, 1, 9); n = np.array([j(E0*(1+x)) for x in z])
    N = trap(n*(1+z)**-3/Hz(z), z)
    return N/(hbc*100)**3*c/(4*np.pi)
def excess(kap, tau, a=(6, 3, 4, 2), sharp=None):
    j = make_j(kap, tau, a, sharp); top = sharp or 3/tau
    E = np.geomspace(max(1e-3, top*1e-3), top*(.98 if sharp else 10), 26)
    r = [flux(j, e)/budget(e) for e in E]; i = int(np.argmax(r)); return r[i], E[i]
def limit(kap, a, sharp=False):
    lo, hi = -1., 9.
    for _ in range(25):
        m = (lo+hi)/2; x = 10**m
        r = excess(kap, 1/x, a, sharp=x if sharp else None)[0]
        lo, hi = (m, hi) if r < 1 else (lo, m)
    return 10**lo
if __name__ == "__main__":
    print("check against glow/scripts/sky.py (sharp cut-offs, 52 um): highest pair energy %.2e eV (there: 0.7 MeV)" % limit(hbc/52e-6, (6, 3, 4, 2), True))
    print("\n 1/kap        flat law, largest 1/tau (eV)    delay law (m2=1), largest 1/tau    photon energy where it binds")
    for L in (40e-6, 20e-6, 10e-6, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-13):
        k = hbc/L; A = limit(k, (6, 3, 4, 2)); B = limit(k, (6, 3, 4, 1))
        print(f" {L:7.0e} m    {A:9.2e}    {B:9.2e}    {excess(k, 1/A)[1]:.1e} eV", flush=True)
