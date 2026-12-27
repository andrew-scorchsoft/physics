"""Referee's own sky budget.  Units hbar=c=1, eV.  Light made at order G with least noise:
 photons per volume, time, energy  j(E) = G/(4 pi^3) int dw ds s f(w,s) theta(s < 4E(w-E)),  f = |g|+Im g (1 for Einstein).
Fits: X and gamma rays, Gruber and others astro-ph/9903492; above 100 MeV, 1410.3696 model A; below 3 keV rounded levels (poorly known 13 eV to 100 eV)."""
import numpy as np
MPl = 1.220890e28; G = MPl**-2; HBC = 1.973269804e-7; HB = 6.582119569e-16; C = 299792458.
eVinv_per_m = 1/HBC
H0 = 67.4e3/C/(3.0856776e22*eVinv_per_m)
def H(z): return H0*np.sqrt(.315*(1+z)**3+.685)
def intensity(E):
    """photons/(cm^2 s sr eV)"""
    k = E/1e3
    if E >= 1e8: return .95e-7*(E/1e8)**-2.32*np.exp(-E/2.79e11)/1e6
    if E >= 6e4: return (.0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)/k/1e3
    if E >= 3e3: return 7.877*k**-.29*np.exp(-k/41.13)/k/1e3
    x = np.log([1e-3, 1e-2, .1, 1, 3, 13, 100, 1000, 3000]); y = np.log([100., 20, 10, 20, 10, 10, 1, .5, .3])
    return np.exp(np.interp(np.log(E), x, y))*1e-13/1.602177e-19/E**2
zn, zw = np.polynomial.legendre.leggauss(16); zn = (zn+1)/2; zw = zw/2
def ratio_matrix(E0, w, s, dwds):
    """flux at E0 over the measured sky, for f = 1 in each (w,s) cell"""
    A = np.zeros((len(E0),)+np.broadcast(w, s).shape); per = (1/(HBC*100))**3*C*100                    # eV^3 -> photons/(cm^2 s eV)
    for i, e in enumerate(E0):
        for z, q in zip(zn, zw):
            E = e*(1+z); A[i] += q*(1+z)**-3/H(z)*(s < 4*E*(w-E))
        A[i] *= G/(4*np.pi**3)*s*dwds*per/(4*np.pi)/intensity(e)
    return A
