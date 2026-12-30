import numpy as np, mpmath as mp
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
ms=[-4.45,-5.955,-6.25,-6.77,-7.20]
theta=lambda r,nu: nu*r-np.arctan(nu*np.tanh(r))
def ball(nu): return brentq(lambda r:theta(r,nu)-np.pi,1e-3,3*np.pi/nu)
def xnu(nu):
    # largest zero of K_{i nu}: scan down from nu (K_{i nu}(x)>0 for x>=nu)
    f=lambda x: mp.re(mp.besselk(1j*nu,x))
    x=mp.mpf(nu); s=mp.mpf('0.995')
    while f(x*s)>0: x*=s
    return mp.findroot(f,(x*s,x),solver='anderson')
def C_trial(nu):
    # rigorous lower bound: Dirichlet sine trial of width l, H->0 limit
    l=np.linspace(np.pi/nu*1.0001,np.pi/nu*4,200001)
    av=(np.exp(2*l)-1)/(2*l)*np.pi**2/(l**2+np.pi**2)
    c=(nu**2-np.pi**2/l**2)/av; i=c.argmax(); return c[i],l[i]
def lam_ball(rw,nu,N=6000):
    # second method: generalized FD eigenproblem -(g''+nu^2 g)= -(C) g/sinh^2, C=(lam+1)(lam+2), g(0)=g(rw)=0
    h=rw/N; r=h*np.arange(1,N); s=np.sinh(r)
    d=(2/h**2-nu**2)*s**2; e=-(1/h**2)*s[:-1]*s[1:]
    w=eigh_tridiagonal(d,e,select='i',select_range=(0,0),eigvals_only=True)[0]
    return -w   # C
if __name__=='__main__':
    print(' m2L2     nu    pi/nu  rho*_ball  excess  HL_max=1/sinh  eps_max=1-tanh | shell width rho_c-rho_w at rho_w=0.5, 1, 2, large')
    for m in ms:
        nu=np.sqrt(-4-m); b=ball(nu)
        sh=[brentq(lambda r:theta(r,nu)-theta(a,nu)-np.pi,a,a+4*np.pi/nu)-a for a in (0.5,1,2,12)]
        print(f'{m:7.3f} {nu:.4f} {np.pi/nu:7.4f} {b:8.4f} {b-np.pi/nu:7.4f} {1/np.sinh(b):.5e} {1-np.tanh(b):.4e} |',' '.join(f'{v:.4f}' for v in sh))
    print('FD check of ball threshold: C-2 at rho* (0 expected; lam=0 <-> C=2):',[f'{lam_ball(ball(np.sqrt(-4-m)),np.sqrt(-4-m))-2:.1e}' for m in ms])
    print('\n m2L2    x_nu = Gamma L (K zero)  small-nu formula  rigorous trial bound  | FD ball sqrt(C)/sinh(rw) at rw=6,8,10 (increasing to x_nu)')
    for m in ms:
        nu=np.sqrt(-4-m); x=float(xnu(nu)); c,l=C_trial(nu)
        ap=2*np.exp((float(mp.arg(mp.gamma(1+1j*nu)))-np.pi)/nu)
        fd=[np.sqrt(max(lam_ball(r,nu),0))/np.sinh(r) for r in (6,8,10)]
        print(f'{m:7.3f} {x:.6f} {ap:.6f} {np.sqrt(c):.6f} (l={l:.3f}) |',' '.join(f'{v:.6f}' for v in fd))
