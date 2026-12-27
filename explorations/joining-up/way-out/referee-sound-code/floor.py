"""Least a the sky allows for the sound-cone law (n = 8), referee's code.  Also with the measured ionising background instead of a rounded level."""
import numpy as np, sky
def worst(a, cs, n=8, ion=False):
    """a in 1/eV"""
    top = 1/(a*np.sqrt(1/cs**2-1)); E0 = np.geomspace(top*3e-3, top*300, 45); w = np.geomspace(top*2e-3, top*1e4, 260); x = np.linspace(np.log(1e-9), 0, 200)
    s = w[:, None]**2*np.exp(x); ds = s*(x[1]-x[0]); dw = w[:, None]*np.log(w[1]/w[0])
    g = ((1-1j*a*np.sqrt(w[:, None]**2*(1/cs**2-1)+s))*(1-1j*a*np.sqrt(s)))**-n
    R = (sky.ratio_matrix(E0, w[:, None], s, ds*dw)*(abs(g)+g.imag)).sum((1, 2)); i = R.argmax(); out = R[i], E0[i]
    if ion:                                                                       # E^2 I at 13.6 eV for J_nu = 2e-23 erg/s/cm2/Hz/sr (z = 0)
        nuI = 2e-23*3.29e15; I = nuI/1.602e-12/13.6**2
        A = sky.ratio_matrix(np.array([13.7]), w[:, None], s, ds*dw)*(abs(g)+g.imag); r = A.sum()*sky.intensity(13.7)/I
        if r > out[0]: out = r, 13.7
    return out
def least(cs, **k):
    lo, hi = -8., 4.
    for _ in range(32):
        m = (lo+hi)/2; lo, hi = (m, hi) if worst(10**m, cs, **k)[0] > 1 else (lo, m)
    return 10**hi, worst(10**hi, cs, **k)[1]
if __name__ == "__main__":
    print("c_s     least a (m)   binds at (eV)   8a/c_s (s)   r0 = 32a/pi (m)   |  using a hydrogen-ionising background J = 2e-23 at z = 0")
    for cs in (.003, .01, .05, .1, .3, .5, .7, .9, .95, .99, .995):
        a, e = least(cs); b, f = least(cs, ion=True); m = sky.HBC
        print(f"{cs:5.3f}   {a*m:.2e}     {e:7.1f}       {8*a*m/cs/sky.C:.2e}     {32*a*m/np.pi:.2e}      |  {b*m:.2e} m ({f:.0f} eV)", flush=True)
    print("Newton's cap: r0 < 4.5e-7 m, so a < %.2e m" % (4.5e-7*np.pi/32))
