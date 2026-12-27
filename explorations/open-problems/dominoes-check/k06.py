# Slow-roll-attractor diffusion on a MONOTONE shelf. x measured in shelf e-folds: dx=-g(x)dN+sqrt(P)dW.
# g=1 on shelf 0<x<w, rises smoothly to G outside. absorb at x=-e, reflect at x=w+e.
# lambda1 from symmetric (Sturm-Liouville) form; beta=P(N-<N> > zc) from expm via eigenvectors.
import numpy as np
from scipy.linalg import eigh_tridiagonal
def run(P,w,G=40.,s=0.03,e=0.25,n=6000):
    xs=np.linspace(-e,w+e,n+1); h=xs[1]-xs[0]; x=xs[1:]           # x[0] adjacent to absorbing wall
    g=lambda x:1+(G-1)*(1/(1+np.exp(x/s*1.))+1/(1+np.exp((w-x)/s)))
    gm=g(x-h/2)            # drift on left link
    # reversible chain with stationary weight; U'=2g/P ; hop rates r_left=D/h^2*B(-dU) etc (Scharfetter-Gummel)
    D=P/2; pe=gm*h/D
    B=lambda z: z/np.expm1(z)
    left=D/h**2*B(-pe)     # rate i->i-1  (with drift)
    right=np.append((D/h**2*B(pe))[1:],0.)  # i->i+1
    d=-(left+right); off=np.sqrt(right[:-1]*left[1:])
    k=min(n,900)
    lam,V=eigh_tridiagonal(d,off,select='i',select_range=(n-k,n-1)); lam=-lam[::-1]; V=V[:,::-1]
    # survival from start x0=w: S(N)=sum_i exp; similarity weights
    lr=np.concatenate([[0],np.cumsum(0.5*np.log(right[:-1]/left[1:]))])  # log sqrt(pi)
    i0=np.argmin(abs(x-w)); 
    a=lr-lr[i0]
    c=V[i0]*(np.exp(np.clip(a,-700,700))@V)
    mean=np.sum(c/lam); S=lambda N: np.sum(c*np.exp(-lam*N))
    return lam[0],mean,S
if __name__=='__main__':
    print('flat well: lambda1=pi^2/4mu^2, exact beta at zc=1')
    for lam in (3,6,10,20,30,36,40):
        mu2=np.pi**2/4/lam; m=np.arange(200); l=(m+.5)**2*np.pi**2/mu2
        S=np.sum(2*(-1)**m/((m+.5)*np.pi)*np.exp(-l*(mu2/2+1)))
        print(' lambda1=%g mu=%.3f beta=%.2e'%(lam,mu2**.5,S))
    print('monotone shelf')
    for P,w in ((.02,2.),(.03,2.),(.04,2.),(.05,2.),(.05,1.),(.1,1.)):
        l,m,S=run(P,w); l2,_,_=run(P,w,n=3000)
        print(' P=%.3f N_shelf=%.1f lambda1=%.2f (half grid %.2f) 1/(2P)=%.1f  <N>=%.2f beta(zc=1)=%.2e'%(P,w,l,l2,1/(2*P),m,S(m+1)))
