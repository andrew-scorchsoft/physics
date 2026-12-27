"""Two laws with a cosmic rest frame that stay dark and don't drag anything. Both leave the class 'positive delay'.
 1. causal, but the kernel takes both signs:  hh = (1-4ix)/(1-ix)^4, x = w tau. Mean delay int t h = 0.
 2. instant smoothing over a length ell in the cosmic frame: hh = exp(-k^2 ell^2/2). No lag, but faster than light over ell.
Drag coefficient of a body: Im F(k.w, k), so a kernel's first moment is what brakes stars."""
import numpy as np
from scipy.optimize import brentq
from sky_delay import matrix, hc, HB, ELL
for L in (40e-6, 10e-6, 1.):
    g = np.geomspace(1e3, hc/L**2*ELL/2, 6000); A, en = matrix(L, g, np.geomspace(3e3, 8.2e11, 200))
    def w1(lt):
        x = g*np.exp(lt)/HB; h = (1-4j*x)*np.exp(-4*np.log1p(-1j*x)); S = np.maximum(np.abs(h)+h.imag, 1e-16*np.abs(h)); return np.log(max((A@S).max(), en@S))
    def w2(ll): S = np.exp(-np.minimum((g/hc*np.exp(ll))**2/2, 700)); return np.log(max((A@S).max(), en@S))
    tau = np.exp(brentq(w1, np.log(1e-32), np.log(1e-15))); ell = np.exp(brentq(w2, np.log(1e-22), np.log(1e-8)))
    om = 3.7e5/1.2e4
    print(f"L={L:g} m: signed kernel needs tau = {tau:.2e} s; left-over drag acts like a delay 20 tau^3 w^2 ~ {20*tau**3*om**2:.0e} s in a neutron star at 370 km/s"
          f"\n          smoothing needs ell = {ell:.2e} m (against a trusted length {L:g} m)")
x = np.array([1e-3, 1e-2]); h = (1-4j*x)/(1-1j*x)**4; print("low-frequency check: Im hh/x^3 =", h.imag/x**3, " (Re hh-1)/x^2 =", (h.real-1)/x**2)
t = np.linspace(0, 60, 600001); k = t**2/2*np.exp(-t)*4-3*t**3/6*np.exp(-t)     # (1-4ix)/(1-ix)^4 = 4(1-ix)^-3 - 3(1-ix)^-4
print(f"time kernel: total {np.trapezoid(k,t):.6f}, mean {np.trapezoid(k*t,t):.1e}, first sign change at {t[np.argmax(k<0)]:.2f} tau")
