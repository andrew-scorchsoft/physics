"""Size of the second-order glow (PROOF.md section 6).  ORDER OF MAGNITUDE.
Trace-only Newton pull, F = 4 pi G/Q^2, used only for 1/(1 m) < Q < 1/(52 micrometres).  Neutral pions as point-like scalars.
Steady production for 13.8 billion years, flat space, no redshift.  The log formula for the kicks is checked in two_kicks.py.
A separate code by the referee is in ../referee-gap-code/finite_age.py.
Run: OMP_NUM_THREADS=1 python age.py"""
import numpy as np
MP, hbc = 1.22089e28, 1.973270e-7                      # eV, eV m
t0 = 13.8e9*3.156e7/6.58212e-16                         # 1/eV
cm = (hbc*100)**3                                       # eV^4 -> eV/cm^3: divide by this
x, wx = np.polynomial.legendre.leggauss(80); m = 1.35e8
def strength(y):
    """|X|^2 (m = 1) over two-body phase space, identical particles, two nearly light-like head-on kicks, pair mass y.
    SAFE leaves out pair spin 0, which depends on how decoherence couples (PROOF.md section 4)."""
    w = y/2; q2 = w*w-1; X = 4/(w*w-q2*x*x)-2
    if SAFE: X = X-np.sum(wx/2*X)
    return .5*np.sum(wx/2*X**2)*np.sqrt(q2)/w/(8*np.pi)
def dens(K, lo=1., hi=52e-6, ymax=200., t=t0):
    """eV/cm^3 made so far in pairs of total energy < K, kicks with 1/Q between hi and lo metres"""
    y = 2+np.geomspace(1e-6, min(ymax, K/m)-2, 500); L = 2*np.log(lo/hi)
    lam = .5*np.pi/2*(4*np.pi)**2*L**2*np.array([strength(v) for v in y])/(2*np.pi)**4*(m/MP)**4
    kk = np.maximum(K*K-(y*m)**2, 0)**1.5*4*np.pi/3                       # int d^3k at fixed pair mass; dP0 P0 = ds/2
    return np.trapezoid(kk*lam*y*m*m, y)/(2*np.pi)**4*t/cm
B1, B2 = 1e-17/1.602177e-19/1e6, 5.8e-7                 # eV/cm^3
print(f"budgets: {B1:.1e} (1e-17 J/m^3) and {B2:.1e} eV/cm^3 (gamma-ray cascades);  threshold 2m = {2*m:.2e} eV")
for SAFE in (True, False):
    print("-- without pair spin 0 (the figures to quote)" if SAFE else "-- all pair spins, record's contact term (not a floor)")
    for lo in (1., 1.04e-4):
        for B in (B1, B2):
            Ks = 2*m*(1+np.geomspace(1e-5, 1, 300)); K = Ks[np.argmax([dens(k, lo) > B for k in Ks])]
            print(f"  kicks 52 um to {lo:g} m, budget {B:.1e}: passed at total pair energy {K/1e9:.4f} GeV; kick boost (K/2)/Q at 52 um {K/2*52e-6/hbc:.0e}, at {lo:g} m {K/2*lo/hbc:.0e}")
        print(f"     made by 0.3 GeV: {dens(3e8, lo):.0e} eV/cm^3")
    for f, n in ((1, 'age'), (42, '100 Mpc'), (4.2e5, '10 kpc')):
        print(f"exactly relativistic, forming time < {n}, pair mass < 4m: 10^{np.log10(dens(hbc**2*t0/f, ymax=4.)/B1):.1f} times the first budget")
for Q, n in ((52e-6, '52 um'), (1., '1 m')): print(f"forming time K/Q^2 at K = 0.3 GeV, {n}: {3e8*(Q/hbc)**2*6.58212e-16:.1e} s   (age 4.4e17 s)")
