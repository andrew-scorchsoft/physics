"""Does the lowest-order number mean anything when it exceeds 1? phi^2 is exactly solvable:
|<0|S|0>|^2 = |det(1+i K D_F)|^-1, K=diag(g h), S=ordered prod exp(-i g h (phi^2-w)/2)."""
from lib import *
import numpy as np
for N in(500,1000,2000):
    rng=np.random.default_rng(N);p,T=sprinkle(N,rng);C,n,s2=order(p);R=R_link(C,n);D=R-R.T;Ab,_,_=absD(D);W=(Ab+1j*D)/2;d=Ab.diagonal()/2
    # causal order: x after y -> W_xy
    F=np.tril(W)+np.tril(W,-1).T
    h,_=window(p,T)
    print(f"N={N} T={T:.2f} w_mid~{d.max():.3f}")
    for g in(.3,1,3,10,30):
        s,ld=np.linalg.slogdet(np.eye(N)+1j*g*h[:,None]*F);low=.5*g*g*(h@(W*W)@h).real;pt=.5*np.log(1+(g*h*d)**2).sum()
        print(f"   g={g:5.1f}  -ln(survival): exact {ld:9.3f}  lowest order {low:9.3f}  point-by-point {pt:9.3f}",flush=True)
# single-point phi^4 factor, Gaussian field of variance w: -ln|<exp(-i lam (phi^4-6w phi^2+3w^2)/24)>|^2 against lowest order lam^2 w^4/24
x,wt=np.polynomial.legendre.leggauss(6000);x=x*9;wt=wt*9*np.exp(-x*x/2)/np.sqrt(2*np.pi)
print('one point, phi^4: a=lam w^2 : exact, lowest order a^2/24')
for a in(.1,.5,1,3,10,30,100):
    z=(wt*np.exp(-1j*a*(x**4-6*x*x+3)/24)).sum();print(f"   {a:6.1f} {-2*np.log(abs(z)):.4f} {a*a/24:.4f}")
