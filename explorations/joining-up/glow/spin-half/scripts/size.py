"""How much electron-positron energy would a Newton-strength pull make?  ORDER OF MAGNITUDE, flat space, steady for 13.8 Gyr.
Pull used only for kicks with 1/Q between 52 micrometres and lo metres.  Rate per d^4P/(2 pi)^4 (../PROOF.md section 6):
   (1/2)(pi/2)(4 pi G)^2 [2 ln(lo/52 um)]^2 (2 pi)^-4 m^4 Phi(y),  Phi = sum over spins of |X|^2 over two-body phase space.
The (2 pi)^-4 comes from the second kick: d^4p1 d^4p2/(2 pi)^8 = d^4P/(2 pi)^4 x d^4p1/(2 pi)^4.
'any mix' keeps J >= 3 and takes 0.55, below every 'least mix' value in mix_small.py.
Budgets: critical density of all the universe's energy; number of electrons in the universe; measured X-ray sky, after the
electrons scatter the microwave background (energy loss 4/3 sigma_T c u gamma^2, one photon of 4/3 gamma^2 <eps> each time).
Run: OMP_NUM_THREADS=1 python size.py"""
import numpy as np
from mix_small import strength
MP, hbc, hb = 1.22089e28, 1.973270e-7, 6.58212e-16; m = 5.10999e5; T0 = 13.8e9*3.156e7/hb; cm3 = (hbc*100)**3
ys = 2+np.geomspace(1e-5, 2e5, 90); b = np.sqrt(1-4/ys**2)
PH = np.array([strength(y) for y in ys])*b/(8*np.pi); PH3 = .55*np.array([strength(y, True) for y in ys])*b/(8*np.pi)
def lam(y, lo, any_mix): return .5*np.pi/2*(4*np.pi/MP**2)**2*(2*np.log(lo/52e-6))**2/(2*np.pi)**4*m**4*np.interp(np.log(y-2), np.log(ys-2), PH3 if any_mix else PH)
def made(K, lo=1., any_mix=False, T=T0, ymax=9e99, n=600):
    """energy and number of electrons plus positrons per cm^3, pair energy < K"""
    y = 2+np.geomspace(1e-5, min(ymax, K/m)-2, n); k = np.sqrt(np.maximum(K*K-(y*m)**2, 0)); M = y*m
    I0 = (K*k-M*M*np.arcsinh(k/M))/2                                      # int k^2 dk/P0
    L = lam(y, lo, any_mix)*M*m/(2*np.pi)**4*4*np.pi*T                      # d^4P = (ds/2) d^3k/P0, ds/2 = M dM
    return np.trapezoid(L*k**3/3, y)/cm3, 2*np.trapezoid(L*I0, y)/cm3
def solve(f, target, a=1.1e6, c=1e14):
    a, c = np.log(a), np.log(c)
    for _ in range(50): h = (a+c)/2; a, c = (a, h) if f(np.exp(h)) > target else (h, c)
    return np.exp(a)
RHOC = 1.0537e4*.674**2; NE = RHOC*.0493/938.3e6*.88                       # eV/cm^3; electrons per cm^3 (Planck 2018 values)
sT, uC, eC = 6.6524e-25, .2606, 6.34e-4                                   # cm^2, eV/cm^3, mean photon eV of the 2.725 K sky
def xray(K, lo=1., any_mix=False, E1=3e3, E2=6e4):
    """eV/cm^3 of 3 to 60 keV light so far.  Electron energies flat between K_pair/2 (1 -+ beta v); no redshift"""
    a = 4/3*sT*uC*2.99792e10/m*hb                                          # dgamma/dt = -a gamma^2, per 1/eV of time
    Kp = np.geomspace(max(2.001*m, 1e-3*K), K, 160); out = np.zeros(len(Kp)); u = (np.arange(24)+.5)/12-1
    g1, g2 = np.sqrt(np.array([E1, E2])/(4/3*eC))
    for i, P0 in enumerate(Kp):
        y = 2+np.geomspace(1e-5, P0/m-2, 90); k = np.sqrt(np.maximum(P0*P0-(y*m)**2, 0)); L = lam(y, lo, any_mix)*y*m*m/(2*np.pi)**4*4*np.pi*k   # per dP0
        for v in u:
            g = P0/2/m*(1+v*np.sqrt(1-4/y**2)*k/P0)                       # one electron; two per pair
            # energy left in the band by an electron of age t, averaged over ages 0..T0
            t = (np.arange(12)+.5)/12*T0; gt = g[:, None]/(1+a*g[:, None]*t); e = np.clip(np.minimum(g, g2)[:, None]-np.maximum(gt, g1), 0, None).mean(1)*m
            out[i] += 2*np.trapezoid(L*e, y)/len(u)*T0/cm3
    return np.trapezoid(out, Kp)
Es = np.geomspace(3, 60, 400); XR = 4*np.pi/2.99792e10*np.trapezoid(7.877*Es**-.29*np.exp(-Es/41.13), Es)*1e3   # astro-ph/9903492: E dN/dE, keV/(cm^2 s sr keV)
if __name__ == '__main__':
    print(f"budgets: critical density {RHOC:.0f} eV/cm^3;  {NE:.1e} electrons/cm^3;  3 to 60 keV sky {XR:.1e} eV/cm^3")
    for y in (2.4, 4., 10.): print(f"  pair mass {y} m: sum over spins of |X|^2, averaged over directions (m = 1): {strength(y):.2f}")
    print("pairs made: K, energy eV/cm^3, number/cm^3 (trace-only | any mix)")
    for K in (4e7, 1.8e8, 1e9, 1e10): e, n = made(K); f, h = made(K, any_mix=True); print(f"  {K:.1e} eV: {e:.1e} {n:.1e} | {f:.1e} {h:.1e};  if 1/(2 pi)^4 were left out: {e*(2*np.pi)**4:.1e}")
    for lo in (1., 1.04e-4):
        for am in (False, True):
            r = [('critical density', solve(lambda K: made(K, lo, am)[0], RHOC)), ('number of electrons', solve(lambda K: made(K, lo, am)[1], NE)), ('X-ray sky', solve(lambda K: xray(K, lo, am), XR, 1e8, 1e12)), ('old light budget 6.2e-5', solve(lambda K: made(K, lo, am)[0], 6.24e-5))]
            print(f"kicks 52 um to {lo:g} m, {'any mix, J>=3' if am else 'trace only'}: "+'; '.join(f"{n}: K = {k/1e9:.2f} GeV, boost at 52 um {k/2*52e-6/hbc:.0e}" for n, k in r), flush=True)
    print("exactly relativistic, any mix: log10 of energy / critical density if pairs may take this long to form (time = K/Q^2, 1 m, pair mass < 4 m)")
    for f, n in ((1, 'age'), (42, '100 Mpc'), (4.2e5, '10 kpc')): print(f"  {n}: {np.log10(made(hbc**2*T0/f, 1., True, ymax=4.)[0]/RHOC):.1f}")
    g = np.array([1e2, 1e3, 1e4]); print("microwave cooling time (yr) at electron energy", g*m, ":", 3*m/(4*sT*uC*2.99792e10*g)/3.156e7, " photon (eV)", 4/3*eC*g*g)
