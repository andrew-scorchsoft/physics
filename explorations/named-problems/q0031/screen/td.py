# time domain, spatially uniform field: a phi(t)+int_0^inf K(T)phi(t-T)dT=0 (units rho=1), K(T)=4pi int_0^T r^2 f(sqrt(T^2-r^2))dr
import numpy as np
from chk import solve_b,g
from mpmath import mpf,mpc,findroot,nstr,factorial
from scipy.special import kv
C=np.pi/24
def run(a,b,k=0.,h=.05,Tmax=16,t=120):
    c=[float(x)/float(factorial(n)) for n,x in enumerate(b)]; a=float(a)
    f=lambda s:sum(cc*(C*s**4)**n for n,cc in enumerate(c))*np.exp(-C*s**4)
    T=np.arange(0,Tmax+h/2,h); x,w=np.polynomial.legendre.leggauss(400)
    K=[]
    for TT in T:   # substitute r=T-u^2.. to resolve light cone: s in [0,min(T,6.5)], r=sqrt(T^2-s^2), r^2 dr -> r s ds
        S=min(TT,6.5); s=(x+1)*S/2; r=np.sqrt(np.maximum(TT**2-s**2,0)); K.append(4*np.pi*np.sum(w*S/2*s*f(s)*(r if k==0 else np.sin(k*r)/k)))
    K=np.array(K); n0=len(T); N=int(t/h); phi=np.zeros(n0+N)
    phi[:n0]=np.exp(-((np.arange(n0)*h-(Tmax-3))/1.0)**2)   # initial pulse history
    W=K*h; 
    for i in range(n0,n0+N): phi[i]=-(W[1:]@phi[i-1:i-n0:-1])/(a+W[0]/2)
    e=phi[n0:]; m=N//6; return [float('%.3g'%abs(e[j*m:(j+1)*m]).max()) for j in range(6)]
a3,b3=solve_b(3,{}); a5,b5=solve_b(5,{4:mpf(102),5:mpf(-35)})
for k in (0.,.7,2.,4.):
    print("k",k,"L3",run(a3,b3,k),"L5",run(a5,b5,k))
