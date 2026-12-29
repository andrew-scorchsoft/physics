# Small independent checks. (1) Theorem 3's label-list rule on a null step. (2) A smooth, bounded mass whose exact signal grows.
import numpy as np
from scipy.special import j0
r=np.random.default_rng(3)
def Ke(s):
    S=s.sum()
    if S==0:return .5
    M=int(64+8*np.sqrt(S)+len(s)**.5*4);R=max(np.sqrt(S),1e-3)
    z=R*np.exp(2j*np.pi*(np.arange(M)+.5)/M)
    return .5*np.mean(np.exp(z)*np.prod(1-s[:,None]/z[None],0)).real
for T,n in((5,40000),(10,20000),(20,8000),(40,2000),(80,300),(160,60)):
    k=[]
    for _ in range(n):
        N=r.poisson(T*T/2);k.append(Ke(np.where(r.random(N)<.5,1.,2.)/2))
    k=np.array(k);G=j0(np.sqrt(1.5)*T)/2
    print("K_e null step 1|2: tau",T,"target %.5f mean %.5f+-%.5f EK2 %.4g"%(G,k.mean(),k.std()/n**.5,(k*k).mean()))
def target(f,T,n):
    h=T/n;G=np.full(n+1,.5);t=np.arange(n)
    out=[]
    for i in range(n):
        H=np.empty(n+1);H[0]=.5;q=f((i+t+1)*h/2)*h*h/16
        a=(1-q)/(1+q);
        Hj=.5
        for j in range(n):
            Hj=(Hj+G[j+1])*a[j]-G[j];H[j+1]=Hj
        G=H
        out.append(G[i+1])
    return np.array(out)
for A in(0,.5):
    T=100;n=1500;g=target(lambda t:1+A*np.cos(2*t),T,n);tau=np.arange(1,n+1)*T/n
    print("mu=1+%g cos 2t: max|G| in tau windows"%A,[(a,float("%.3g"%abs(g[(tau>a-10)&(tau<=a)]).max())) for a in(20,40,60,80,100)],"Mathieu rate A/4m =",A/4)
