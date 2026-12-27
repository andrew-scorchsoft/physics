"""Key step of Theorem A for one extra point: E[D_z phi(x)] = g(z) g(x-z) + Rest, and Rest/(g g) -> 0 as z and x-z are boosted apart.
Rest by Monte Carlo integration; at low boost the whole thing is also checked by adding z to real sprinklings."""
import numpy as np,sys; sys.path.insert(0,"../solve")
from predict import john,L5,C
from green import data
from scipy.special import gammaln
rng=np.random.default_rng(1)
def sprink(t,eta,n):       # uniform in the interval from 0 to tau=t*(cosh eta,sinh eta,0,0)
    out=[];
    while sum(map(len,out))<n:
        m=4*n; T=rng.random(m)*t; X=(rng.random((m,3))-.5)*t; r=np.sqrt((X**2).sum(1)); k=(r<T)&(r<t-T); out.append(np.c_[T[k],X[k]])
    p=np.concatenate(out)[:n]; c,s=np.cosh(eta),np.sinh(eta); return np.c_[c*p[:,0]+s*p[:,1],s*p[:,0]+c*p[:,1],p[:,2:]]
sq=lambda p:p[...,0]**2-(p[...,1:]**2).sum(-1); tau=lambda p:np.sqrt(np.maximum(sq(p),0))
vec=lambda t,eta:t*np.array([np.cosh(eta),np.sinh(eta),0,0])
def model(name):
    if name=="J4": t,g,_=john(4.,8.); lam=4/(2*np.pi*6**.5); return (t,g),(lambda n:-lam*(n==0)),(lambda V:lam*np.exp(-V))
    e=.3; t,r,_,a=L5(e,8.); b,a=data(5,{4:230,5:-80}); b=-b/a
    P=lambda n,V:np.exp(n*np.log(V+1e-300)-V-gammaln(n+1)) if n>=0 else 0*V
    dU=lambda V:e*e*sum(b[n]*(P(n-1,e*V)-P(n,e*V)) for n in range(6))
    from math import comb
    w=np.array([e*sum(b[m]*comb(n,m)*e**m*(1-e)**(n-m) for m in range(min(5,n)+1)) for n in range(400)]); return (t,r),(lambda n:w[n]),dU
def f1(name,t,eta,n=400000):
    (tt,gg),u,dU=model(name); g=lambda p:np.interp(tau(p),tt,gg); z=vec(t,-eta/2); y=vec(t,eta/2); V0=C*t**4
    p=sprink(t,-eta/2,n); q=sprink(t,eta/2,n); K=lambda s:dU(C*sq(s)**2)     # u=z-p, v=z+q
    A=V0*V0*g(z-p)*K(p+q)*g(y-q); B=V0*g(z-p)*K(p+y); D=V0*K(z+q)*g(y-q); G=g(z)*g(y)
    R=A+B+D+K(z+y); return G,R.mean(),R.std()/n**.5
def direct(name,t,eta,n):
    (tt,gg),u,dU=model(name); z=vec(t,-eta/2); x=z+vec(t,eta/2); tx=tau(x); V=C*tx**4; r=[]
    for _ in range(n):
        p=np.r_[[np.zeros(4)],sprink(tx,0,rng.poisson(V)),[z],[x]]; p=p[np.argsort(p[:,0])]; iz=np.where((p==z).all(1))[0][0]
        d=p[:,None]-p[None]; c=(sq(d)>0)&(d[...,0]>0); o=[]
        for keep in (np.arange(len(p)),np.delete(np.arange(len(p)),iz)):
            cc=c[np.ix_(keep,keep)].astype(np.int64); w=np.where(cc>0,u(cc@cc),0.); f=np.zeros(len(keep)); f[0]=1
            for i in range(1,len(f)): f[i]=w[i,:i]@f[:i]
            o.append(f[-1])
        r.append(o[0]-o[1])
    r=np.array(r); return r.mean(),r.std()/n**.5
for nm,t in (("J4",1.6),("L5 eps .3",2.2)):
    print(nm,"tau of each step",t); k=nm[:2]
    for eta in (0,.8,2,3,4,6,8,10):
        G,R,e=f1(k,t,eta); s=f"  rapidity gap {eta:4}: g g {G:.4e}  rest/gg {R/G:9.5f} +- {e/abs(G):.5f}"
        if eta in (0,.8): m,me=direct(k,t,eta,150000); s+=f"   total/gg {1+R/G:.3f}, direct sprinklings {m/G:.3f} +- {me/abs(G):.3f}"
        print(s,flush=True)
