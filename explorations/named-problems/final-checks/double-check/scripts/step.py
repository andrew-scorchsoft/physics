# Method 2: direct time stepping of the 4D radial renewal equations; no Laplace transform, no series
import numpy as np, numba as nb, sys
from rate import fb, load, solve
Z=0.2078862249773546  # -zeta(-1/2)
@nb.njit(parallel=True,fastmath=True)
def conv_at(n,h,f,R,na):
    # (f*R)(tau_n) = (2pi/t^2) int int a b f(a) R(b) sqrt(lambda), a+b<=t
    t=n*h; out=np.zeros(n+1)
    m=min(n,na)
    for i in nb.prange(1,m+1):
        a=i*h; e=t-a; s=0.
        p2=(t+a)**2
        for j in range(1,n-i):
            b=j*h; s+=b*R[j]*np.sqrt((e*e-b*b)*(p2-b*b))
        # end-point correction for sqrt singularity at b=e
        if n-i>=1:
            s+= Z*np.sqrt(h)*e*R[n-i]*np.sqrt(2*e*(p2-e*e)) 
        out[i]=a*f[i]*s*h
    return 2*np.pi/t**2*out.sum()*h
def volterra(src,ker,lam,h,na):
    N=len(src); R=np.zeros(N); R[0]=src[0]
    for n in range(1,N): R[n]=src[n]+lam*conv_at(n,h,ker,R,na)
    return R
def vol2(srcf,kerf,lam,T,h,supp,extr=True):
    o=[]
    for hh in (h,h/2):
        x=np.arange(int(round(T/hh))+1)*hh; o.append(volterra(srcf(x,hh),kerf(x,hh),lam,hh,int(supp/hh)))
    return (4*o[1][::2]-o[0])/3,o[1]
