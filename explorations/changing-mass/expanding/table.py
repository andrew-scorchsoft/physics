"""Kernel exact in 2D de Sitter space for one mass. usage: table.py m2/H2 H2/rho nmax > file
g(V)=(1/2)F(-nu,nu+1;1;1-s), s=exp(H^2V/2), nu(nu+1)=-m^2/H^2.  k(n)=(1/2)Sum_k c_k (-1)^k Delta^k[x^n](1), step eps=H^2/2rho,
c_k=Prod_{i<k}(i(i+1)+m^2/H^2)/k!^2.  Then E k(Poisson(rho V)) = g(V).  All terms with k<=n; high precision because signs alternate."""
import sys
from mpmath import mp,mpf
M,h,nmax=mpf(sys.argv[1]),mpf(sys.argv[2]),int(sys.argv[3]); mp.prec=int(120+4*nmax**.5*8+nmax)
eps=h/2; c=[mpf(1)]
for k in range(nmax): c.append(c[-1]*(k*(k+1)+M)/mpf(k+1)**2)
c=[x*(-1)**k for k,x in enumerate(c)]
D=[mpf(1)]     # D[k]=Delta^k x^n at 1, n=0
for n in range(nmax+1):
    print("%.17g"%(sum(a*b for a,b in zip(c,D))/2))
    new=[(1+k*eps)*D[k]+(k*eps*D[k-1] if k else 0) for k in range(len(D))]+[len(D)*eps*D[-1]]
    D=new
