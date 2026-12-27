"""Final referee, check 3.  The headline numbers from scratch, in eV units (hbar = c = 1).
A. 0.7 MeV and its table: photon spectrum of the order-G floor G s against the Gruber and Fermi fits, production since z = 1.
B. "Exactly relativistic, order G only": 69 m (pairs must form within 100 Mpc) from the 5.8e-7 eV/cm^3 cascade budget.
C. Section 6: order-G^2 pions, with the full amplitude, with contact terms removed, and for the worst mix of spin 2 and spin 0
   that keeps Newton's static pull (4 f2 - f0 = 3), using pair spins 4 and up only.
Run: OMP_NUM_THREADS=1 python headline.py   (about 30 s)"""
import numpy as np
from scipy.optimize import brentq, minimize
from spin4 import amp, fit, cut, parts, DIR, W, sq
G = 1/1.220890e28**2; hc = 1.97326980e-7; hbar = 6.582120e-16; cm3 = (hc*100)**3; Mpc = 3.0857e22/hc
H0 = 67.4e3/3.0857e22*hbar; H = lambda z: H0*np.sqrt(.315*(1+z)**3+.685)
def sky(E):                                                          # eV/(cm^2 s sr eV), energy flux per energy
    k = E/1e3
    if E >= 1e8: return .95e-7*(E/1e8)**-2.32*np.exp(-E/2.79e11)/1e6*E
    return 7.877*k**-.29*np.exp(-k/41.13) if k < 60 else .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05
Z = np.linspace(0, 1, 101)
def flux(E0, mu, Lam):                                               # dN/dE per volume and time = G mu^4 (Lam-E)/(8 pi^3)
    r = G*mu**4*np.clip(Lam-E0*(1+Z), 0, None)/(8*np.pi**3)/(1+Z)**2/((1+Z)*H(Z))
    return np.trapezoid(r, Z)*E0/cm3*2.99792458e10/(4*np.pi)        # eV/(cm^2 s sr eV)
def top(L, loud=1.):
    mu = hc/L; f = lambda lg: np.log(max(flux(e, mu, 10**lg)/sky(e)/loud for e in 10**lg*np.geomspace(1e-3, .999, 150) if e > 3e3))
    return 10**brentq(f, 4.5, 11.8)
if __name__ == "__main__":
    print("A. highest pair energy (eV), boost, and with a sky ten times brighter")
    for L in (52e-6, 1e-3, .1, 1.): t = top(L); print(f"   {L:8.1e} m: {t:.2e}  {t*L/hc:.0e}  {top(L, 10):.2e}")
    ell = 100*Mpc; tz = np.trapezoid((1+Z)**-4/((1+Z)*H(Z)), Z)
    def dens(mu): K = np.geomspace(1e-5, 1, 4000)*mu*mu*ell/2; return np.trapezoid(K**2*(mu**4-(2*K/ell)**2), K)*4*np.pi*G/4/(2*np.pi)**4*tz/cm3
    print(f"B. 100 Mpc, vacuum: {hc/10**brentq(lambda l: np.log(dens(10**l)/5.8e-7), -12, -2):.0f} m (write-up: 69)")
    m = 1.35e8; L2 = 2*np.log(1/52e-6); t0 = 13.8e9*3.156e7/hbar; B1 = 1e-17/1.602177e-19/1e6
    xg, wg = np.polynomial.legendre.leggauss(80)
    def S(w, mode):
        """<|X|^2> over directions with F = 4 pi G/Q^2 taken out, m = 1, kicks almost light-like"""
        q2 = w*w-1; X = 4/(w*w-q2*xg*xg)-2
        if mode == 'nocontact': X = X-np.sum(wg*X)/2
        if mode == 'mix': return np.interp(np.log(q2), LQ, MIX)*q2**4
        return np.sum(wg*X*X)/2
    def worst(w, Q1=.01, Q2=.02):
        w1 = w+(Q2**2-Q1**2)/4/w; k = np.sqrt(w1*w1+Q1*Q1); X, _ = amp(DIR, w, np.array([w1, 0, 0, k]), np.array([2*w-w1, 0, 0, -k]), 1.)
        P = parts(cut(X, DIR, fit(X)))*np.array([4, -4/6, -4/6, 4/36])[:, None]       # units of 4 pi G/Q^2 at each kick
        h = lambda g: np.sum(W*np.abs(g[0]*g[1]*P[0]+g[0]*(4*g[1]-3)*P[1]+(4*g[0]-3)*g[1]*P[2]+(4*g[0]-3)*(4*g[1]-3)*P[3]))
        r = [minimize(h, s, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-15, maxiter=2000)) for s in ((0, 0), (1, 1), (.7, .7), (3, -3), (-3, 3), (.75, .75))]
        b = min(r, key=lambda o: o.fun); return b.fun, b.x, h((1, 1)), h((0, 0))
    ws = np.sqrt(1+np.geomspace(.03, 3, 12)); R = [worst(w) for w in ws]; LQ = np.log(ws**2-1); MIX = np.array([r[0] for r in R])/(ws**2-1)**4
    for i in (0, 5, 8, 11): print(f"   q^2={ws[i]**2-1:.3f}: worst mix {R[i][0]:.2e} at f2 = {R[i][1].round(2)}; Einstein {R[i][2]:.2e}; trace only {R[i][3]:.2e}; same at Q/5: {worst(ws[i], .002, .004)[0]:.2e}")
    def rho(K, mode, ymax=4., t=t0):
        d = min(ymax, K/m)-2; y = 2+np.geomspace(1e-5*d, d, 300)
        lam = np.array([.5*S(v/2, mode)*np.sqrt(1-4/v**2)/(8*np.pi) for v in y])*.5*np.pi/2*(4*np.pi*G)**2*L2**2/(2*np.pi)**4*m**4
        return np.trapezoid(4*np.pi/3*np.maximum(K*K-(y*m)**2, 0)**1.5*lam*y*m*m, y)/(2*np.pi)**4*t/cm3
    print("C. eV/cm^3 made by 0.3 GeV; energy where the two budgets are passed; log10 of the excess if forming time < age, 100 Mpc, 10 kpc")
    for mode in ('full', 'nocontact', 'mix'):
        E = [2*m*10**brentq(lambda l: np.log(rho(2*m*10**l, mode)/B), 1e-9, 1) for B in (B1, 5.8e-7)]
        print(f"   {mode:10}: {rho(3e8, mode):.0e};  {E[0]/1e9:.3f}, {E[1]/1e9:.3f} GeV;  ", [round(float(np.log10(rho(hc**2*T, mode)/B1)), 1) for T in (t0, 100*Mpc, .01*Mpc)])
