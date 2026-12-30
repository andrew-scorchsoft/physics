# own code: thresholds, rates, buffers, slabs, cut-off, B, fatal threshold
import mpmath as mp, numpy as np
from scipy.linalg import eigh_tridiagonal
mp.mp.dps=20
def rs(nu): return mp.findroot(lambda r: nu*r-mp.atan(nu*mp.tanh(r))-mp.pi, (mp.pi+mp.atan(nu))/nu)
def xnu(nu):
    f=lambda x: mp.re(mp.besselk(1j*nu,x))
    # scan down from nu
    x=mp.mpf(nu)*1.2; s=f(x)
    while True:
        y=x*0.97
        if f(y)*s<0: return mp.findroot(f,(y,x),solver='anderson')
        x=y
HL=mp.mpf('2.46e-31'); rw=mp.asinh(1/HL); print('rho_w',mp.nstr(rw,6))
for m in (-4.45,-5.955,-6.25,-6.77,-7.2):
    nu=float(mp.sqrt(-4-m)); r=rs(nu); x=xnu(nu)
    ND=int(mp.floor((nu*rw-mp.atan(nu))/mp.pi))
    # static global AdS cut-off: omega=0 regular Dirichlet radius
    F=lambda y: mp.re(mp.hyp2f1(1+0.5j*nu,1-0.5j*nu,2,-mp.sinh(y)**2))
    y=mp.mpf(1);
    while F(y)>0: y+=0.05
    rc=mp.findroot(F,(y-0.05,y),solver='anderson')
    print(m,'nu%.4f'%nu,'rho*',mp.nstr(r,6),'x',mp.nstr(x,6),'G/H',mp.nstr(x/HL,3),'ND',ND,'static cut r_c/L',mp.nstr(rc,5),'sinh',mp.nstr(mp.sinh(rc),4),
     'buffer d=1,2,3,5 rates',[mp.nstr(x*mp.e**(-d),3) for d in(1,2,3,5)], 't(109 efold)/s',mp.nstr(109*37e-6/2.998e8/x,3))
# thresholds in nu for rho_w and with buffers
for R in (rw,mp.asinh(1/mp.sqrt(2*0.17e-32))):
  for d in (0,3,10):
    n=mp.findroot(lambda n:n*(R-d)-mp.atan(n)-mp.pi, mp.pi/(R-d-1)); 
    # Gamma/H=110: large-rho, pi/nu = R-d-gamma-ln110
    n2=mp.pi/(R-d-mp.euler-mp.log(110)); print('rho_w',mp.nstr(R,4),'buf',d,'m2_thr',mp.nstr(-4-n*n,7),'m2 for Gamma>110H',mp.nstr(-4-n2*n2,7))
# B check
for e in ('1e-4','1e-6'):
    mp.mp.dps=40; e=mp.mpf(e); r0=mp.atanh(1-e); I=lambda f,b: mp.quad(f,mp.linspace(0,b,12))
    br=mp.sinh(r0)**4-4/(1-e)*I(lambda t:mp.sinh(t)**4,r0); print('B bracket*4eps',mp.nstr(br*4*e,8))
print('B',mp.nstr(24*mp.pi**2/8.7e-121,4))
# finite-rho dS Dirichlet rate -> flat
def dsrate(nu,R,n=60000):
    from scipy.sparse import diags; from scipy.sparse.linalg import eigsh
    h=R/n; r=h*np.arange(1,n); w=np.sinh(r)**2
    # -g'' - nu^2 g = -(C) g/sinh^2 ; symmetrise
    s=np.sinh(r); d=(2/h**2-nu**2)*s*s; o=-(1/h**2)*s[:-1]*s[1:]
    E=eigh_tridiagonal(d,o,select='i',select_range=(0,0))[0][0]; C=-E # (l+1)(l+2)=C
    if C<0.0: return E,None
    l=-1.5+np.sqrt(.25+C); return l,l/np.sinh(R)
for nu,R in((1.3982,6.),(1.3982,9.),(1.789,2.3),(1.789,2.4)): print('dS',nu,R,dsrate(nu,R))
