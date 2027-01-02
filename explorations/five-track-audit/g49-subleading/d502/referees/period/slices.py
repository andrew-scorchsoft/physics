"""Same toy, g=1. Flux of each generator through two phase slices, by direct quadrature, and the z=0 boundary term.
Change of divided integral = int rho [ -O0/g + (dV)(arg q) ] / int rho  for the slice arg q = const."""
import numpy as np
x,wx=np.polynomial.legendre.leggauss(400); X=3.5*(x+1)/1; WX=3.5*wx         # |chi| in 0..7
r,wr=np.polynomial.legendre.leggauss(600)
def avg(f,intz):
    num=den=0
    for xi,w in zip(X,WX):
        rad=40/xi**2; N=rad*(r+1)/2; W=wr*rad/2; e=np.exp(-xi**2*N)
        base=w*xi**5*np.exp(-xi**4/4)
        if intz:
            num+=base*np.einsum('i,j,ij',W*e,W*e,f(xi**2,N[:,None],N[None,:])*np.ones((len(N),)*2)); den+=base*(W@e)**2
        else: num+=base*np.sum(W*e*f(xi**2,N,0)); den+=base*(W@e)
    return num/den
one=lambda q,N,R:q; zero=lambda q,N,R:0*q
# generator: (body O0, rate on w, rate on z); K_w,K_z signs chosen so that the sum is strict
G={'kappa=X c c*':(1,1,1),'K_w':(0,-1,0),'K_z':(0,0,-1),'sum (strict)':(1,0,0)}
for intz in (False,True):
    m=avg(one,intz); print('z integrated' if intz else 'z probe','<X> =',round(m,6))
    for k,(b,rw,rz) in G.items(): print(f'   {k:14s} slice arg w: {(-b+rw)*m:+.6f}   slice arg z: {(-b+rz)*m:+.6f}')
# boundary term: int d^2z X e^{-X R} = pi * (value at z=0)
q=1.7; R=40/q*(r+1)/2; print('int dR X e^{-XR} =',float(np.sum(wr*20/q*q*np.exp(-q*R))),' boundary value at z=0 = 1')
