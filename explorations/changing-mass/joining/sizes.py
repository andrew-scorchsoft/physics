"""Link 1, sizes. Coherence between two places of a mass M is at most BC = exp(-X), X = (rho/8) int (dpsi)^2 d^4x,
psi = 4 x (conformal factor's log) = (4/3) G M/r (spin-0 part of linearised Einstein). int d^3x (1/r1-1/r2)^2 = 4 pi d."""
import numpy as np
G,c,hb=6.674e-11,2.998e8,1.0546e-34; lP=np.sqrt(hb*G/c**3); print("Planck length",lP)
# check of 4 pi d by the transform: int d^3k/(2pi)^3 (4pi/k^2)^2 2(1-sin(kd)/(kd)) = (16/1) int dk (1-sin k/k)/k^2 * d
k=np.linspace(1e-4,4000,8_000_001); I=16*(np.trapezoid((1-np.sin(k)/k)/k**2,k)+1/k[-1]); print("integral/d",I,"4pi",4*np.pi)
def X4(M,d,T): return (1/8)*(16/9)*4*np.pi*(G*M/c**2)**2*d*c*T       # X * l^4
u=1.6605e-27
M,d,T,con=86.9*u,0.54,1.04,0.28      # Asenbaum/Kovachy rubidium numbers as quoted in arXiv:1604.07810
x=X4(M,d,T); print(f"Rb: X at Planck density {x/lP**4:.1e}; time for X=1: {T*lP**4/x:.1e} s; smallest spacing allowed {(x/-np.log(con))**.25:.1e} m = {(x/-np.log(con))**.25/lP:.1e} l_P")
R=0.1; y=1e-4*(G*M/c**2)**2*R*c*T
print(f"Rb, cautious order-only guess (1e-4, 0.1 m): X {y/lP**4:.1e}; spacing {(y/-np.log(con))**.25:.1e} m")
# kicks: a = c^2 grad psi/4, psi white with strength l^4 (space-time volume in m^4); Gaussian body of width s
s=0.01; Sa_max=(1.74e-15)**2
geom=(3/(2*s**2))/(4*np.pi*s**2)**1.5/3          # one component of int k^2 |f|^2 d^3k/(2pi)^3
l4=Sa_max/(2*(c**4/16)/c*geom); print(f"LISA Pathfinder: spacing below {l4**.25:.1e} m")
F=(4*np.pi/3)*lP**2*d**2; print(f"web's total disturbance over the least possible at 1/k = {d} m: {4/lP**4*F:.1e}")
print("rms volume scatter needed, over Poisson, at least", f"{np.sqrt(x/lP**4/-np.log(con)):.1e}", "cautious", f"{np.sqrt(y/lP**4/-np.log(con)):.1e}")
