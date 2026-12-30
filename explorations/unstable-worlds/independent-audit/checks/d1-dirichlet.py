# interior BF-violating mode, worst-case (Dirichlet) wall. Phi''+4coth x Phi'+[mu2/sinh^2 x+4+nu^2]Phi=0
import numpy as np, mpmath as mp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
def phi0(nu,x):   # regular SO(4,1)-invariant solution, phi0(0)=1
    s,c=np.sinh(x),np.cosh(x)
    return 3/(nu**2*(1+nu**2))*(-nu)*(nu*np.cos(nu*x)/s**2-np.sin(nu*x)*c/s**3)
def x1(nu): return brentq(lambda x: nu*np.cos(nu*x)*np.sinh(x)-np.sin(nu*x)*np.cosh(x), (np.pi*1.0000001)/nu,1.4999*np.pi/nu)
def spectrum(nu,xw,n=6000,k=4):
    # dz=dx/sinh x, u=ln tanh(x/2) = z<0 ; psi=a^{3/2}Phi ; -psi''+[15/4 coth^2... ]psi=mu2 psi
    # V = (a^{3/2})''/a^{3/2}+m2 a^2, a=sinh x, d/dz=sinh d/dx -> (3/2)a_zz/a+(3/4)(a_z/a)^2 ; a_z=s c, a_zz=s(c^2+s^2)
    zw=np.log(np.tanh(xw/2)); 
    # grid uniform in y where -z=e^y - handle both ends: use x-type mapping t=ln(-z)
    t=np.linspace(np.log(-zw),np.log(40.),n+2)[1:-1]; h=t[1]-t[0]; z=-np.exp(t)
    s=-1/np.sinh(z); c=np.sqrt(1+s*s)
    U=1.5*(c*c+s*s)+0.75*c*c-(4+nu**2)*s*s
    # psi=sqrt(-z) chi: -chi_tt+(1/4+z^2 U)chi=mu2 z^2 chi
    zz=z*z; d=(2/h**2+0.25+zz*U)/zz; e=-1/h**2/np.sqrt(zz[1:]*zz[:-1])
    w=eigh_tridiagonal(d,e,select='i',select_range=(0,k-1),eigvals_only=True); return w
def kfirst(nu): # largest zero of K_{i nu}
    f=lambda y: float(mp.re(mp.besselk(1j*nu,mp.mpf(y))))
    y=nu; s0=np.sign(f(y))
    while True:
        y2=y*0.98
        if np.sign(f(y2))!=s0: return brentq(f,y2,y)
        y=y2
for nu in (0.5,1.0,2.0):
    X=x1(nu); r=[]
    for f in (0.97,1.03,2.0):
        w=spectrum(nu,X*f); r.append((f,w[:2].round(4) if f<1.5 else w[:3]))
    xw=2*X; k=kfirst(nu)
    print("nu",nu,"x1",round(X,4),"(pi+atan nu)/nu",round((np.pi+np.arctan(nu))/nu,4),"lowest mu2 at 0.97,1.03,2 x1:",r)
    print("   lowest mu2*(1/sinh xw)^2 =",spectrum(nu,xw)[0]/np.sinh(xw)**2," -k^2:",-k**2, " centre/wall amplitude 1/|phi0(xw)| at 1.5x1:",1/abs(phi0(nu,1.5*X)),"e^{2x}/4 scale",np.exp(3*X)/4)
HL=np.sqrt(8.7e-121/3)/(8.1e-35)*37e-6; xw=np.arcsinh(1/HL)
nc=brentq(lambda n:x1(n)-xw,0.01,1); print("HL",HL,"xw",xw,"critical nu",nc,"nu^2",nc**2)
# scalar Laplacian in the 8 on the flag (scale only): -lap H = sum_a (1/alpha_a^2) 2 (r_a.H) r_a, |r_a|=2
for nm,s1,s2,LR in(("p1",2.877364985,6.653314122,.539064),("p2",3.550911054,6.345679578,.5443313),("round",1,1,1)):
    r=[np.array(v) for v in ((2,0),(-1,3**.5),(1,3**.5))]
    M=2*(s1*np.outer(r[0],r[0])+s2*np.outer(r[1],r[1])+np.outer(r[2],r[2])); print(nm,"L^2*lap_8 eigen",np.linalg.eigvalsh(M)*LR**2)
