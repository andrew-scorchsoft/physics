"""Second code for the sky limits (written by the referee, copied unchanged from rest-frame/referee-code/sky_check.py).
In eV units, shares no code with sky.py.  Needs numpy, scipy.  About 1 min.
Part A: the four rows of the table.  Part B: the length for an exactly relativistic average law, with
(i) pairs cut at the age of the universe, (ii) at 100 Mpc, (iii) at the photon's own absorption length,
(iv) refraction off the microwave background, done two ways."""
import numpy as np
from scipy.optimize import brentq
MP = 1.220890e28; G = 1/MP**2; hbc = 1.973270e-7            # eV m
Mpc = 3.085678e22/hbc; H0 = 67.4e3/299792458/Mpc; Hz = lambda z: H0*np.sqrt(.315*(1+z)**3+.685)
cm3 = (hbc*100)**3                                          # eV^4 -> eV/cm^3: divide by cm3
trap = np.trapezoid
# ---- observed photons /cm2/s/sr/eV
def xray(E):
    k = E/1e3
    I = np.where(k < 60, 7.877*k**-.29*np.exp(-k/41.13), .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)
    return I/k/1e3
fermi = lambda E, A=(.95e-7, 2.32, 279e9): A[0]*(E/1e8)**-A[1]*np.exp(-E/A[2])/1e6
sky = lambda E: np.where(E < 1e8, xray(E), fermi(E))
def flux(E0, mu, K, zmax=1., ell=100*Mpc):
    """photon spectrum today from dR/dk = G k (mu^4 - (2k/ell)^2)/(16 pi^3), each photon flat in 0..k"""
    z = np.linspace(0, zmax, 60); n = 0*z
    for i, x in enumerate(z):
        E = E0*(1+x)
        if E < K:
            k = np.linspace(E, K, 400); n[i] = trap(2/k*G*k*np.maximum(mu**4-(2*k/ell)**2, 0)/(16*np.pi**3), k)
    # n: photons per volume, time, energy at z; comoving density today per E0
    N = trap(n*(1+z)**-3*(1+z)/((1+z)*Hz(z)), z)                       # eV^2
    return N/(hbc*100)**3*2.99792458e10/(4*np.pi)                      # -> per cm2 s sr eV
print("A. largest pair energy (eV)   vacuum pairs, ELL = 100 Mpc      then with zmax=5, and with the sky x10")
def lim(L, f=1., zmax=1.):
    mu = hbc/L
    def g(lk):
        K = np.exp(lk); E = np.geomspace(3e3, min(K*.999, 8e11), 90)
        return np.log(max(flux(e, mu, K, zmax)/sky(e) for e in E)/f)
    return np.exp(brentq(g, np.log(2e4), np.log(3e12), xtol=1e-3))
for L in (52e-6, 1e-3, .1, 1.):
    print(f"  {L:8.1e} m: {lim(L):.2e}   {lim(L, zmax=5.):.2e}   {lim(L, 10.):.2e}")
E = np.geomspace(1e8, 8.2e11, 4000)
print("energy density of Fermi's isotropic light above 0.1 GeV: %.1e eV/cm3" % (4*np.pi/2.998e10*trap(E*fermi(E), E)))
# ---- B
W = 5.8e-7*cm3
T0 = 2.7255*8.617333e-5; me = 510998.95; al = 1/137.036
rho = np.pi**2/15*T0**4; n1 = 44/135*al**2*rho/me**4
print("B. n-1 from the microwave background = %.2e;  shift 2(n-1)w^2 = (%.2f neV w/TeV)^2" % (n1, np.sqrt(2*n1)*1e12*1e9))
# absorption length: Dominguez-type table read from ebltable up to 100 TeV, microwave background computed
def lam_cmb(w):
    s = np.geomspace(1.0001, 1e4, 1200); b = np.sqrt(1-1/s)            # s = s/(4 me^2)
    sig = np.pi*al**2/(2*me**2)*(1-b*b)*((3-b**4)*np.log((1+b)/(1-b))-2*b*(2-b*b))
    phi = np.array([trap((sig*s)[:i+1], s[:i+1]) for i in range(1, len(s))]); x = s[1:]     # e = x me^2/w
    e = x*me**2/w; ph = 1/np.pi**2*e**2/np.expm1(np.clip(e/T0, 0, 600))
    return 1/trap(ph*2/x**2*phi, e)                                     # 1/2 int dmu (1-mu) n sigma
tabE = np.array([1, 3, 10, 20, 30, 50, 80, 100.])*1e12; tabL = np.array([466, 288, 120, 38, 16.2, 6., 3.2, 2.6])*Mpc  # franceschini2017
KK = np.geomspace(1e11, 1e15, 1200)
Lc = np.array([lam_cmb(w) for w in KK[::10]]); Lc = np.exp(np.interp(np.log(KK), np.log(KK[::10]), np.log(Lc)))
Labs = 1/(1/Lc+1/np.exp(np.interp(np.log(KK), np.log(tabE), np.log(tabL))))     # table held flat above 100 TeV
print("   absorption length (Mpc):", [(f"{e/1e12:.0f} TeV", round(float(np.interp(e, KK, Labs)/Mpc), 3)) for e in (1e13, 3e13, 1e14, 2e14, 5e14, 1e15)])
z = np.linspace(0, 1, 200); path = trap((1+z)**-4/((1+z)*Hz(z)), z)
t0 = .95/H0
def energy(mu, mode, ell):
    """energy put into light so far; pair counts if 2k/|s| < ell(k)"""
    lo = 2*KK/ell; D = 2*n1*KK**2; hi = mu**2; ok = lo < hi
    if mode == 'vacuum': J = (hi**2-lo**2)/2                              # int s ds, all five directions
    elif mode == 'drop':                                                 # drop pairs with s < shift
        l2 = np.maximum(lo, D); ok = l2 < hi; J = (hi**2-l2**2)/2
    elif mode == 'refr':                                                 # helicity 2 only: (2/5)(s+D)^2/|s|, both signs of s
        F = lambda s, D: s*s/2+2*D*s+D*D*np.log(s)
        J = .4*(F(hi, D)-F(np.minimum(lo, hi), D))
        l3 = np.minimum(hi, D); m = l3 > lo                               # spacelike side: s = -x, x < D
        Fm = lambda x, D: x*x/2-2*D*x+D*D*np.log(x)
        J = J+.4*np.where(m, Fm(l3, D)-Fm(np.minimum(lo, l3), D), 0)
    return trap(np.where(ok, G/(16*np.pi**4)*4*np.pi*KK**2/2*J, 0), KK)*path
for name, ell in (("age of the universe", t0+0*KK), ("1000 Mpc", 1000*Mpc+0*KK), ("100 Mpc", 100*Mpc+0*KK), ("10 Mpc", 10*Mpc+0*KK),
                  ("absorption length", np.minimum(Labs, 1000*Mpc)), ("10 kpc", .01*Mpc+0*KK)):
    out = []
    for mode in ('vacuum', 'drop', 'refr'):
        for f in (1.,):
            r = [energy(hbc/L, mode, ell)/W for L in np.geomspace(1, 3000, 500)]
            Ls = np.geomspace(1, 3000, 500); a = np.where(np.array(r) > 1)[0]
            out.append(f"{mode} {Ls[a[-1]]:.0f} m" if len(a) else f"{mode} none")
    print(f"   pairs cut at {name:20s}:", ";  ".join(out))
for f in (1e-1, 10):
    r = [energy(hbc/L, 'vacuum', np.minimum(Labs, 1000*Mpc))/W/f for L in Ls]; r2 = [energy(hbc/L, 'refr', np.minimum(Labs, 1000*Mpc))/W/f for L in Ls]
    print(f"   absorption length, ceiling x{f}: vacuum {Ls[np.where(np.array(r)>1)[0][-1]]:.0f} m, refr {Ls[np.where(np.array(r2)>1)[0][-1]]:.0f} m")
w = np.sqrt((hbc/40)**2/(2*n1)); print("shift equals mu^2 at 1/mu = 40 m for w = %.1e eV;  at 52 um and 0.7 MeV shift/mu^2 = %.1e" % (w, 2*n1*(7e5)**2/(hbc/52e-6)**2))
