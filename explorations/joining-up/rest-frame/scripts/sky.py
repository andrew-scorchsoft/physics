"""How far can Einstein's average pull on light hold, if gravity is a classical metric?

Region assumed: photon pairs with invariant mass m < mu and total wavenumber k < Lam in the cosmic rest frame.
Least noise 8 pi G/m^2 per spin-2 direction gives, per unit 4-volume,
   d(pairs) = l^2/(8 pi^3) k^2 dk/w m^2 dm^2,   l^2 = hbar G/c^3,   photon energies flat over the pair's range.
A pair counts only if it forms in less than ELL:  m^2 > 2 k/ELL  (Cline, Jeon and Moore's point, hep-ph/0311312).
Run: OMP_NUM_THREADS=1 python sky.py
"""
import numpy as np
from scipy.optimize import brentq
hb, G, c, eV, Mpc = 1.054571817e-34, 6.67430e-11, 299792458., 1.602176634e-19, 3.0857e22
l2 = hb*G/c**3; hc = hb*c/eV                      # hc: eV m
H0, Om = 67.4e3/Mpc, 0.315; H = lambda z: H0*np.sqrt(Om*(1+z)**3+1-Om)
ELL = 100*Mpc
def j(E, mu, Lam, ell=ELL):
    """photons per (m^3 of volume, m of ct, 1/m of wavenumber E), narrow cone (mu << Lam)"""
    k = np.geomspace(E, Lam, 300) if E < Lam else np.array([E, E])
    if E >= Lam: return 0.
    f = 2/k*l2/(8*np.pi**3)*k*np.clip(mu**4-(2*k/ell)**2, 0, None)/2
    return np.trapezoid(f, k)
def I(E0eV, mu, Lam, zmax=1.0, **kw):
    """photons / cm^2 s sr eV today"""
    z = np.linspace(0, zmax, 41); K = E0eV/hc
    v = [j(K*(1+x), mu, Lam, **kw)*(1+x)**-3*(1+x)/((1+x)*H(x)) for x in z]
    n = np.trapezoid(v, z)*c                       # 1/m^3 per (1/m)
    return n/hc*c/(4*np.pi)*1e-4
def obs(E):
    """measured isotropic background, photons / cm^2 s sr eV (E in eV)
    Gruber et al. astro-ph/9903492 eq. for 3 keV-100 MeV;  Fermi-LAT 1410.3696 above 100 MeV (model A)."""
    k = E/1e3
    if E < 1e8:
        e = 7.877*k**-.29*np.exp(-k/41.13) if k < 60 else .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05
        return e/k/1e3
    M = E/1e6; return .95e-7*(M/100)**-2.32*np.exp(-M/279e3)/1e6
def energy(mu, Lam, zmax=1.0, ell=ELL):
    """eV/cm^3 today put into photons, all energies"""
    k = np.geomspace(Lam*1e-4, Lam, 2000)
    e = np.trapezoid(l2/(8*np.pi**3)*k*k*np.clip(mu**4-(2*k/ell)**2, 0, None)/2, k)   # 1/m^5 (energy hbar c k)
    z = np.linspace(0, zmax, 200); t = np.trapezoid((1+z)**-4/((1+z)*H(z)), z)*c
    return e*t*hc*1e-6
E = np.geomspace(3e3, 8e11, 160)
def excess(mu, Lam, **kw):
    return max(I(e, mu, Lam, **kw)/obs(e) for e in E if e < hc*Lam)
WCAS = 5.8e-7                                      # eV/cm^3, eq (1) quoted in 1603.03989; they argue for less
if __name__ == "__main__":
    print(f"l^2 = {l2:.3e} m^2;  1 eV = {1/hc:.3e} /m")
    print("\nlength 1/mu     largest Lam allowed      as energy        Lam/mu     set by")
    for L in [52e-6, 1e-3, 1e-1, 1., 10., 100., 200., 300.]:
        mu = 1/L; hi = min(8e11/hc, mu**2*ELL/2)
        a = excess(mu, hi)
        if a > 1:
            lo = 4e3/hc
            Lam = brentq(lambda x: np.log(excess(mu, np.exp(x))+1e-300), np.log(lo), np.log(hi)); Lam = np.exp(Lam); who = "X/gamma-ray sky"
        else:
            hi = mu**2*ELL/2
            if energy(mu, hi) > WCAS:
                Lam = brentq(lambda x: np.log(energy(mu, np.exp(x))/WCAS), np.log(8e11/hc), np.log(hi)); Lam = np.exp(Lam); who = "total TeV-to-GeV energy"
            else: Lam = np.nan; who = f"no limit (energy {energy(mu, hi):.1e} at the forming edge, {hc*hi:.1e} eV)"
        print(f"{L:9.2e} m   {Lam:10.2e} /m   {hc*Lam:10.2e} eV   {Lam/mu:9.1e}   {who}")
    print("\nIf the average law is exactly relativistic, only the forming time cuts the pairs: k < mu^2 ELL/2")
    for ell in [10*Mpc, 100*Mpc, 1000*Mpc]:
        f = lambda x: np.log(energy(np.exp(x), np.exp(2*x)*ell/2, ell=ell)/WCAS)
        mu = np.exp(brentq(f, np.log(1e-5), np.log(1.)))
        print(f"  ELL = {ell/Mpc:5.0f} Mpc: light must stop feeling Einstein's pull below 1/mu = {1/mu:6.0f} m;  pair energy reaches {hc*mu**2*ell/2:.1e} eV")
    # by hand: energy ~ l^2 mu^4 Lam^3/(48 pi^3) x path
    mu, Lam = 1/52e-6, 1e6/hc
    print(f"\ncheck, 52 um and 1 MeV: code {energy(mu, Lam):.3e} eV/cm^3, by hand {l2*mu**4*Lam**3/(48*np.pi**3)*hc*1e-6:.3e} x path(m) with path ~ 6e25-1e26")
    print("spectrum there vs sky:", [(f"{e:.0e} eV", f"{I(e, mu, Lam)/obs(e):.1e}") for e in (1e4, 1e5, 5e5)])
    for f in (.1, 10): 
        g = lambda x: np.log(excess(mu, np.exp(x))*f+1e-300)
        print(f"  sky limit moved by x{1/f:g}: Lam -> {hc*np.exp(brentq(g, np.log(4e3/hc), np.log(1e10/hc))):.2e} eV")
