"""D263 role I. The price of Einstein-sign frame dragging from a medium with no Gauss law.  Run: python3 i_gain.py"""
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad

print("1. Kramers-Kronig: a field with inertia and a wrong-sign steady response must have gain")
Om,g=1.3,0.2
im=lambda w:-g*w/((Om**2-w**2)**2+g**2*w**2)          # Im chi, chi=-1/(Om^2-w^2-i g w): stable, damped, wrong sign
print("   int Im chi/w dw = %.6f ; (pi/2) chi(0) = %.6f"%(quad(lambda w:im(w)/w,0,np.inf,limit=400)[0],-np.pi/2/Om**2))
t=np.linspace(0,150,150001); h=np.zeros((2,)); dt=t[1]
for _ in t: h=h+dt*np.array([h[1],-1-Om**2*h[0]-g*h[1]])
print("   switched on from nothing it settles (stably) to %.5f, target %.5f"%(h[0],-1/Om**2))

print("2. Helicity average for conserved T at k=omega/c: excitation via transverse T_0i against graviton emission")
th,ph=sp.symbols('theta phi',real=True); n=sp.Matrix([sp.sin(th)*sp.cos(ph),sp.sin(th)*sp.sin(ph),sp.cos(th)])
av=lambda f:sp.simplify(sp.integrate(sp.integrate(sp.expand_trig(sp.expand(f))*sp.sin(th),(th,0,sp.pi)),(ph,0,2*sp.pi))/(4*sp.pi))
for q in (sp.diag(1,1,-2),sp.Matrix([[0,1,0],[1,0,0],[0,0,0]])):
    P=sp.eye(3)-n*n.T; Qn=q*n; vec=(P*Qn).dot(P*Qn); X=P*q*P; tt=(X*X).trace()-X.trace()**2/2
    v,s=av(vec),av(tt); print("   <|T_0i^perp|^2>=%s  <TT^2>=%s  ratio 16piG|T0i|^2/(8piG TT^2)=%s"%(v,s,2*v/s))

print("3. Spontaneous ionisation of a ground-state atom, s shell -> d wave, hydrogen-like")
G,hb,c,me,e=6.6743e-11,1.054572e-34,2.99792458e8,9.10938e-31,1.602177e-19
a0,Eh=5.29177e-11,27.2114
terms={1:(1,[(0,2.0)]), 2:(2,[(0,1/2**.5),(1,-1/2**1.5)])}   # R_ns(r)=sum c r^m exp(-r/n)
def R2(nsh,eps):       # radial integral of r^2 between R_ns and the energy-normalised Coulomb d wave, Z=1, closed form
    kk=mp.sqrt(2*eps); eta=-1/kk; C=4*mp.exp(-mp.pi*eta/2)*abs(mp.gamma(3+1j*eta))/mp.factorial(5)
    n0,cs=terms[nsh]; p=mp.mpf(1)/n0+1j*kk
    I=sum(cf*mp.gamma(7+m)*p**(-7-m)*mp.hyp2f1(3-1j*eta,7+m,6,2j*kk/p) for m,cf in cs)
    return mp.re(mp.sqrt(2/(mp.pi*kk))*C*kk**3*I)
mp.mp.dps=15
# check: closure sum of |R2|^2 over continuum + bound d states should be <r^4>=22.5 for 1s
grid=np.concatenate([np.linspace(0.002,1,120),np.linspace(1.02,8,120)]); tab={s:np.array([float(R2(s,mp.mpf(x)))**2 for x in grid]) for s in (1,2)}
cont=np.trapezoid(tab[1],grid)+tab[1][0]*grid[0]
bound=0
for N in range(3,25):
    A=sp.sqrt(sp.Rational(2,N)**3*sp.factorial(N-3)/(2*N*sp.factorial(N+2))); r=sp.symbols('r',positive=True)
    p=sp.Poly(sp.expand((2*r/N)**2*sp.assoc_laguerre(N-3,5,2*r/N)*2*r**4),r); al=sp.Rational(1,N)+1
    bound+=float((A*sum(cf*sp.factorial(m[0])/al**(m[0]+1) for m,cf in p.terms()))**2)
print("   closure check 1s: continuum %.3f + bound %.3f = %.3f, exact <r^4> = 22.5"%(cont,bound,cont+bound))
I31=1.7330284046061897   # <3d|r^2|1s>, units a0^2
w31=4/9*Eh*e/hb; print("   check: hydrogen 3d->1s graviton rate %.2e /s (Boughn & Rothman gr-qc/0605052: 5.7e-40)"%(2*G*w31**5/(5*hb*c**5)*(2/3)/5*(me*a0**2*I31)**2))
nat=1e6/131.29*6.02214e23; yr=3.156e7
for s,Z,lab in ((1,53.7,"K"),(2,49.85,"L (2s only)")):
    w=(grid+0.5/s**2)*Z**2*Eh*e/hb                       # rad/s
    # sum_ij|q_ij|^2 = (2/3) me^2 a0^4 R2^2 Z^-4 ; energy density scales as 1/(Z^2 Eh)
    d=2*G*w**5/(5*hb*c**5)*(2/3)*me**2*a0**4/Z**4*tab[s]  # per s per scaled Hartree, one electron
    E=(grid+0.5/s**2)*Z**2*Eh/1e3
    per=2*d*nat*yr/(Z**2*Eh/1e3)                          # events/(t yr keV), two electrons
    print("   Xe %s: threshold %.1f keV"%(lab,E[0]),"| per tonne-year-keV:",", ".join("%.0f keV: %.1e"%(E[i],per[i]) for i in (0,30,60,119,160)))
    cum=np.concatenate([[0],np.cumsum((per[1:]+per[:-1])/2*np.diff(E))]); print("      total up to %.0f keV: %.1e per tonne-year"%(E[119],cum[119]))
print("   length at 1 keV hbar c/E = %.1e m; at 40 keV %.1e m"%(hb*c/(1e3*e),hb*c/(4e4*e)))
