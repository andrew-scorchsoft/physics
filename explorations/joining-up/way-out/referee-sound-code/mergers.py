"""[referee] Neutron stars that outrun the sound: drag, orbit, and the phase of a gravitational-wave signal.
Drag on a compact body at speed v through the cosmic frame, all k with k a << 1:
   dv/dt = -(4 pi G <rho>/3) (8a/c) c (M^2-1)^(3/2)/M^2,  M = v/c_s > 1;   zero for M <= 1.
Mass 1.4+1.4, <rho> = 2.4e17 kg/m^3 (uniform, 14 km: the weakest case) or 5e17 (typical).
Phase: Psi''(f) = 2 pi/(df/dt).  Fisher error on the size of the drag, with chirp mass, mass ratio, spin term, time and phase all free."""
import numpy as np, floor, sky
from scipy.integrate import cumulative_trapezoid as ct, quad
Gn = 6.6743e-11; c = 299792458.; Ms = 1.98841e30; GMs = Gn*Ms/c**3
def F(M): return np.where(M > 1, np.maximum(M*M-1, 0)**1.5/M**2, 0)
def adrag(v, cs, a, rho): return 4*np.pi*Gn*rho/3*8*a/c*c*F(v/cs)                       # m/s^2, v in c
def check():
    v, cs, a = .3, .1, 1e-4                                                              # direct k-integral for a Gaussian ball (width 1), G = 1, c = 1
    I = lambda k: k*np.exp(-k*k)*quad(lambda m: m*np.imag((1-1j*a*k*np.sqrt((m*v/cs)**2-1))**-8*(1+a*k*np.sqrt(1-(m*v)**2))**-8), cs/v, 1)[0]
    f = 2*4*np.pi/(2*np.pi)**2*quad(I, 0, 12)[0]; rho = np.pi**-1.5/8
    return f, 4*np.pi*rho/3*8*a*F(v/cs)
def run(cs, a, rho, f0, f1, S, snr, M=2.8, eta=.25, n=60000):
    f = np.geomspace(f0, f1, n); m = M*GMs; V = (np.pi*m*f)**(1/3); v1 = V/2                # each star's speed (equal masses)
    fd = 96/5*np.pi**(8/3)*(m*eta**.6)**(5/3)*f**(11/3)
    E = .5*eta*M*Ms*c*c*V**2; dfd = 1.5*f*(2*1.4*Ms*adrag(v1, cs, a, rho)*v1*c)/E         # E ~ f^(2/3): df/dt = (3/2) f P/E
    integ = lambda y: ct(ct(y, f, initial=0), f, initial=0)
    d = integ(-2*np.pi*dfd/fd**2); h = [d, np.ones(n), f, f**(-5/3), f**-1., f**(-2/3)]
    w = f**(-7/3)/S(f); w /= np.trapezoid(w, f); h = [x/np.sqrt(np.trapezoid(w*x*x, f)) if i else x for i, x in enumerate(h)]
    Fm = snr**2*np.array([[np.trapezoid(w*x*y, f) for y in h] for x in h]); D = np.sqrt(np.diag(Fm)); D[D == 0] = 1
    cyc = 2*np.pi*ct(f*dfd/fd**2, f, initial=0)[-1]                                          # radians of signal lost to the drag
    return cyc, (np.sqrt(np.linalg.inv(Fm/np.outer(D, D))[0, 0])/D[0] if D[0] > 1e-12 and cyc > 0 else np.inf)
aligo = lambda f: (lambda x: x**-4.14-5*x**-2+111*(1-x**2+x**4/2)/(1+x**2/2))(f/215)        # rough shapes only; scaled to the quoted signal-to-noise
et = lambda f: (lambda x: (2.39e-27*x**-15.64+.349*x**-2.145+1.76*x**-.12+.409*x**1.1)**2)(f/100)
if __name__ == "__main__":
    print("check of the drag formula against the k-integral, Gaussian ball: %.5e, %.5e" % check())
    cap = 4.5e-7*np.pi/32
    print("drag rates at a = floor, <rho> = 2.4e17: for v >> c_s the e-folding time is 1/((4 pi G rho/3) 8a/(c c_s)) = %.1f years" % (1/(4*np.pi*Gn*2.4e17/3*1.7e-16)/3.156e7))
    print("\n                        GW170817-like (23 Hz up, SNR 32)                       ET-like (3 Hz up, SNR 600)")
    print(" c_s    a floor (m)    radians lost at the floor   size/1-sigma   a excluded above (2 sigma)     radians     size/1-sigma")
    for rho in (2.4e17, 5e17):
        print(f" <rho> = {rho:.1e}")
        for cs in (.004, .01, .02, .03, .05, .07, .1, .13, .16):
            a = floor.least(cs)[0]*sky.HBC; x, s = run(cs, a, rho, 23., 1500., aligo, 32.); y, t = run(cs, a, rho, 3., 1500., et, 600.)
            print(f" {cs:5.3f}  {a:.1e}      {x:9.2e}                {1/s:8.1e}       {min(2*s*a, 9):.1e} m (cap {cap:.0e})     {y:9.2e}    {1/t:8.1e}", flush=True)
