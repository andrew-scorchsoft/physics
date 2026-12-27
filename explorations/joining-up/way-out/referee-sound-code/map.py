"""[referee] The allowed strip of (a, c_s) after the published GW170817 limit, and the 1-2 cm condition.
Published: a steady line-of-sight acceleration A gives Delta Psi = (25/65536 eta^2)(GM/c^3)(A/c) v^-13; GW170817: -1.5e-6 < A/c < 2.2e-6 per second, 90% (2302.09651, eq 3 and section 3.1).
Drag at rate Gam on both stars gives the same power of v.  The size of the ratio is worked out here two ways."""
import numpy as np, floor, sky
from scipy.integrate import cumulative_trapezoid as ct
from mergers import F, GMs, Gn, c
eta, m = .25, 2.8*GMs; Gam = 1e-9
f = np.geomspace(1, 1000, 400001); v = (np.pi*m*f)**(1/3); fd = 96/5*np.pi**(8/3)*(m*eta**.6)**(5/3)*f**(11/3); dfd = 3*Gam*f      # dE/dt = -2 Gam E, E ~ f^(2/3)
P = -2*np.pi*dfd/fd**2                                                                            # delta Psi''
A = 25/65536/eta**2*m*v**-13.; k = abs(P[2000]/np.gradient(np.gradient(A, f), f)[2000])/Gam
print(f"A/c equivalent to a drag rate Gam: {k:.3f} Gam (by hand: {3/128*40/208*5/32*65536/25:.3f} Gam)")
rate = lambda cs, a, rho, v: 4*np.pi*Gn*rho/3*8*a/c*F(v/cs)/v                                      # 1/s
cap = 4.5e-7*np.pi/32; vb = (np.pi*m*23)**(1/3)/2
print(f"speed of each star at 23 Hz: {vb:.3f} c.  Limit used: A/c < 2.2e-6 per second, <rho> = 2.4e17 kg/m^3, full drag formula at 23 Hz")
print("  c_s     least a (sky)   largest a      set by        room (factor)   A/c at the least a, 1/s")
for cs in (.0036, .005, .01, .02, .03, .04, .06, .1, .3, .5, .9, .99, .9999):
    a0 = floor.least(cs)[0]*sky.HBC; g = 1.846*rate(cs, 1., 2.4e17, vb); a1 = min(cap, 2.2e-6/g if g > 0 else 9)
    print(f"  {cs:6.4f}   {a0:.1e} m      {a1:.1e} m    {'GW170817' if a1 < cap else 'Newton, 1 mm'}    {a1/a0:6.0f}         {g*a0:.1e}")
print("One centimetre condition: next braking term equals the first when L^3 (pi/R)^2 = c T for a star with density sin(x)/x:")
for R in (1e4, 1.2e4): print(f"   R = {R:.0f} m: L = {(c*1.8e-22*(R/np.pi)**2)**(1/3)*100:.2f} cm; a tenth of the first when L = {(c*1.8e-23*(R/np.pi)**2)**(1/3)*100:.2f} cm")
