"""Illustrative canonical FDM half-power scale and history sensitivity; neither is a flux likelihood."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

h0=67.4; omega_m=.315; omega_r=9.2e-5
h=lambda a: np.sqrt(omega_r/a**4+omega_m/a**3+1-omega_m-omega_r)
# Hu, Barkana & Gruzinov 2000 use k in Mpc^-1 for this approximate canonical transfer shape.
xh=brentq(lambda x:(np.cos(x**3)/(1+x**8))**2-.5,0.,1.)
for m in [1.14697e-21,1e-20,3e-20,1e-19]:
    khalf=9*xh/1.61*(m/1e-22)**(4/9)
    print(f'{m:.5g} eV, illustrative k_half={khalf:.3f}/Mpc')
for z in [4.2,4.6,5.0]:
    a=1/(1+z); kpara=(10**-2.2)*h0*h(a)*a,(10**-.7)*h0*h(a)*a
    print(f'z={z:g}: k_parallel={kpara[0]:.3f}..{kpara[1]:.3f}/Mpc assuming fixed reference H')
# For a smooth transient in inverse mass between a=1e-4 and 0.1 (z=9), compare free
# nonrelativistic wave phases on one prescribed background. m matches at both ends and
# throughout all three forest bins. This isolates dispersion; it is not a growth solution.
ai=1e-4; ae=.1; af=1/5.6

def inv_ratio(loga):
    t=np.clip((loga-np.log(ai))/np.log(ae/ai),0,1)
    return 1+np.sin(np.pi*t)**2

def phase_kernel(loga):
    a=np.exp(loga); return 1/(a*a*h(a))

l0,l1,l2=np.log([ai,ae,af]); baseline=quad(phase_kernel,l0,l2)[0]
modified=quad(lambda t:phase_kernel(t)*inv_ratio(t),l0,l2,points=[l1])[0];
print('integrated dispersive phase ratio, same mass before and after the transient:',modified/baseline)
