"""Three checks. numpy only.
1. Lemma 5: |Q| <= 2.4+0.8 sqrt(n), over random and climbing monotone label grids at the edge W = rho/4
2. Theorem 3: the label-only rule K_s, mean and mean square, for masses that depend on u only
3. Theorem 6: the noise floor against an exact rule with the reference fixed at m^2 (labels m^2 +- D point by point)"""
import numpy as np, math
from scipy.special import j0, jv, eval_laguerre
from check2 import shuffle_avg, chain
from bound import M
rng=np.random.default_rng(5)
worst=0
for n in (3,10,30,100,300):
    best=0
    for t in range(60 if n<100 else 15):
        kind=t%5
        if kind==0: W=np.sort(rng.random((n,n)),axis=1)[:,::-1]
        elif kind==1: W=(np.arange(n)[None,:]<rng.integers(0,n+1,(n,1)))*1.
        elif kind==2: W=np.repeat((np.sin(np.arange(n)*rng.random()*3)>0)[:,None],n,1)*1.
        elif kind==3: W=((np.sin(np.arange(n)*2*np.pi/(1+rng.random()*30))+1)/2)[:,None]*np.ones(n)
        else: c=n*(.5+.5*np.sin(np.arange(n)*rng.random()*2)); W=(np.arange(n)[None,:]<c[:,None])*1.
        best=max(best,abs(shuffle_avg(W,4.)))
    print("lemma 5: n",n,"largest |Q|",round(best,4),"bound",round(2.4+.8*n**.5,2))
def Ks(m,rho):
    n=len(m); e=np.zeros(n+1); e[0]=1
    for a in m: e[1:]+=a*e[:-1].copy()
    k=np.arange(n+1); s=0; w=1.
    for i in k: s+=w*e[i]; w*=-1/(2*rho)/(i+1)
    return s/2
for tau in (4.,8.,12.):
    L=tau/2**.5; f=lambda u: np.where(u<.4*L,.3,1.5)+.3*np.sin(3*u); r=[]
    for _ in range(40000 if tau<10 else 10000):
        n=rng.poisson(L*L); r.append(Ks(f(rng.random(n)*L),1.))
    r=np.array(r); u=(np.arange(20000)+.5)/20000*L; a,b=f(u).mean(),(f(u)**2).mean(); X=math.sqrt(2*L*L*a); kap=b/(2*a)
    ex=sum(kap**j/math.factorial(j)*jv(j,X)**2 for j in range(40))/4
    print("K_s tau",tau,"mean",round(r.mean(),5),"+-",round(r.std()/len(r)**.5,5),"true",round(j0(X)/2,5),"| mean square",round((r**2).mean(),6),"+-",round((r**2).std()/len(r)**.5,6),"formula",round(ex,6))
def fixedref(tau,D):
    L=tau/2**.5; n=rng.poisson(L*L); u=np.r_[0,np.sort(rng.random(n))*L,L]; v=np.r_[0,rng.random(n)*L,L]; d=np.r_[0,rng.choice([-D,D],n),0]
    R=np.triu((v[:,None]<v[None,:]),1).astype(float); N=np.rint(R@R).astype(int); T=eval_laguerre(np.arange(n+2),.5)/2; Q=T[N]*R
    X=np.zeros(n+2)
    for j in range(1,n+2): X[j]=Q[0,j]-(d[1:j]*X[1:j])@Q[1:j,j]
    return X[-1]
for D in (.5,1.):
    for tau,R in ((6.,20000),(10.,8000),(20.,1500),(30.,300)):
        r=np.array([fixedref(tau,D) for _ in range(R)])
        print("floor: D",D,"tau",tau,"exact rule rms",round((r**2).mean()**.5,3),"+-",round((r**2).std()/R**.5/2/(r**2).mean()**.5,3),"floor",round(M(tau,1.,D)[0]**.5,3),"mean",round(r.mean(),3),"true",round(j0(tau)/2,3))
