"""D=2 covering term computed by quadrature (no Monte Carlo): z between o and x, both steps volume 1, light-cone boost L.
E D_z G = g(1)^2 + covered; covered = iint g+ (dU/dV)(V(y,y')) g+ , using E D_z U = d(mean U)/dV for count-only rules."""
import numpy as np
from mpmath import mpf
from exact2d import resolvent,fromU,sork,ev
from math import factorial
def run(name,U,nmax):
    g=resolvent(fromU(U,40)); co=np.array([float(c)/factorial(i)**2 for i,c in enumerate(g)])
    G=lambda V:np.polynomial.polynomial.polyval(V,co)
    u=[U(n) for n in range(nmax+2)]
    def dU(V):
        s=0
        for n in range(nmax+1): s=s+float(u[n+1]-u[n])*V**n/factorial(n)
        return s*np.exp(-V)
    x,w=np.polynomial.legendre.leggauss(28); t=(x+1)/2; X=t**4; Wt=w/2*4*t**3
    x2,w2=np.polynomial.legendre.leggauss(12); Y=(x2+1)/2; Wy=w2/2
    a,b=np.meshgrid(X,Y,indexing='ij'); wa=np.outer(Wt,Wy)     # y=z-(La,b/L); y'=z+(c/L,Ld)
    print(name,"g(1)^2=%.6f"%G(1.)**2)
    for L in (1,2,4,8,16,32,64,128):
        ap=np.append(a.ravel(),1.);bp=np.append(b.ravel(),1.)          # last point = atom y=o
        W=np.append(wa.ravel()*G((1-a)*(1-b)).ravel(),1.)
        V=np.outer(ap,1/L**2*0+0*ap)+ (L*ap[:,None]+bp[None,:]/L)*(bp[:,None]/L+L*ap[None,:])
        print("  L=%-4d covered=%.6f"%(L,W@dU(V)@W))
run("link -1",lambda n:-1 if n==0 else 0,2)
run("expo -1",lambda n:-mpf('.5')**n,60)
run("sork2 1",sork(1),4)
