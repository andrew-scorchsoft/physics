import mpmath as mp, numpy as np
from s1_thresholds import xnu, ball
mp.mp.dps=60
# --- probe instanton action: B = sigma L^4 Vol(S4) b(eps), b = sinh^4 r0 - 4 rho c(r0), c'=sinh^4, tanh r0=1/rho=1-eps
def b(eps):
    r=mp.atanh(1-eps); c=mp.sinh(4*r)/32-mp.sinh(2*r)/4+3*r/8
    return mp.sinh(r)**4-4*c/(1-eps)
print('eps, eps*b(eps) (->1/4):',[(e,mp.nstr(mp.mpf(e)*b(mp.mpf(e)),8)) for e in ('1e-1','1e-2','1e-4','1e-8','1e-16')])
c=299792458.; l4=8.1e-35   # reduced Planck length sqrt(8 pi G hbar/c^3), m
L=37e-6; Lam=8.7e-121      # l4^2 Lambda4 (their benchmark)
invH=np.sqrt(3/Lam)*l4; HL=L/invH; eps=HL**2/2
print(f'1/H={invH:.3e} m = {invH/c/3.156e7:.3e} yr;  HL={HL:.3e}; eps={eps:.3e}; rho_w=asinh(1/HL)={np.arcsinh(1/HL):.3f}; L/c={L/c:.3e} s')
B=24*np.pi**2/Lam
print(f'B=24 pi^2/(l4^2 Lambda4)=8 pi^2/(H l4)^2={B:.4e} = {8*np.pi**2*(invH/l4)**2:.4e}; 4pi^2L^2/(eps l4^2)={4*np.pi**2*L**2/eps/l4**2:.4e};  log10 e^B={B/np.log(10):.3e}')
rw=np.arcsinh(1/HL)
for LDk in (1e-32,1e-31):
    l5=(l4**2*L*LDk/2)**(1/3); print(f'L Delta k={LDk:.0e}: l5={l5:.2e} m, ln(L/l5)={np.log(L/l5):.1f}')
l5=(l4**2*L*1e-32/2)**(1/3)
print('\n m2L2   x=Gamma L  1/Gamma[s]  Gamma/H   e-folds to nonlinear  t_nl[s]  t_nl H  N_D(interior)  log10(#neg modes of instanton)  log10(phi0/phi_w)  phi0/phi_w/(2/eps)|sin th')
for m in (-4.45,-5.955,-6.25,-6.77,-7.20):
    nu=np.sqrt(-4-m); x=float(xnu(nu)); G=x*c/L
    N=1.5*np.log(L/l5)+np.log(2*np.sqrt(2)*np.pi/x)
    th=nu*rw-np.arctan(nu); lam=x/HL
    print(f'{m:7.3f} {x:.5f}  {1/G:.3e}  {x/HL:.3e}   {N:6.1f}   {N/G:.3e}  {N/x*HL:.2e}   {int(th//np.pi)}   {4*np.log10(lam)-np.log10(12):.1f}   {np.log10(nu*np.sqrt(1+nu**2)/12)+2*rw/np.log(10):.1f}   {nu*np.sqrt(1+nu**2)/12:.3f}')
# regular M2=0 mode: phi(0)/phi_w check
nu=mp.mpf('1.5'); f=lambda r:(mp.sin(nu*r)*mp.cosh(r)-nu*mp.cos(nu*r)*mp.sinh(r))/mp.sinh(r)**3
for r in (6,8,10):
    th=nu*r-mp.atan(nu*mp.tanh(r)); print('check amplification r=%d:'%r, mp.nstr(nu*(1+nu**2)/3/f(r)*mp.sin(th)/mp.exp(2*r),8),'->',mp.nstr(nu*mp.sqrt(1+nu**2)/12,8))
