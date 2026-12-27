"""Constant U=-k in 2D. Exact: Poisson chaos gives S=W^2+W^2*S, W=-k J0(2 sqrt(kV)).
In the basis V^j/(j!)^2 <-> s^(j+1) the convolution is a product, so S~=f/(1-f), f=k^2 s/sqrt(1+4ks)."""
import subprocess,numpy as np
from mpmath import mp,mpf,taylor,factorial,binomial,besselj,sqrt
mp.dps=80
B='sim2d'
def S(k,V,N=260):
    k=mpf(k);f=[mpf(0)]+[k**2*(-k)**j*binomial(2*j,j) for j in range(N)]
    a=[mpf(0)]*(N+1)
    for n in range(1,N+1): a[n]=f[n]+sum(f[i]*a[n-i] for i in range(1,n))
    return float(sum(a[n]*mpf(V)**(n-1)/factorial(n-1)**2 for n in range(1,N+1)))
for k,Vs,R in((1.0,(5,20,60,120),(200000,100000,40000,20000)),(0.5,(20,100,300,800),(100000,40000,15000,6000))):
    s0=(4*k+(16*k*k+4*k**4)**.5)/(2*k**4)
    print(f'k={k} predicted asymptotic d ln S/d tau = {(2/s0)**.5:.4f}')
    for V,r in zip(Vs,R):
        x=np.array(subprocess.run([B,'0',str(k),str(V),str(r),'5'],capture_output=True,text=True).stdout.split(),float)
        W=float(-k*besselj(0,2*sqrt(k*V)))
        print(f' V={V:4d} tau={(2*V)**.5:5.1f} mean {x.mean():+.4f}+-{x.std()/r**.5:.4f} (exact {W:+.4f})  E phi^2 {np.mean(x*x):.4f}+-{np.std(x*x)/r**.5:.4f} (exact {S(k,V):.4f})  median phi^2 {np.median(x*x):.4f} kurt {np.mean(x**4)/np.mean(x*x)**2:.1f}',flush=True)
