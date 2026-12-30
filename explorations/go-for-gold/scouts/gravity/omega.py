"""Stronger causality condition I4 > |omega|^2 (t is a global time function), 5D-flat case.
curl omega = V grad M - M grad V + (K.grad L - L.grad K)/2.  Pair solution w_ab=(p-xa)x(p-xb) * c/(ra rb rab (ra+rb+rab)); c and overall formula checked by finite differences."""
import numpy as np,sys
from bubbles import setup,fields,points
def omega(q,X,P,r,p):
    ra=np.linalg.norm(p[:,None]-X[None],axis=2); w=np.zeros_like(p)
    for a in range(len(q)):
        for b in range(a+1,len(q)):
            G=q[a]*q[b]*np.prod([P[I][b]-P[I][a] for I in range(3)])
            w+=G*np.cross(p-X[a],p-X[b])/(ra[:,a]*ra[:,b]*r[a,b]*(ra[:,a]+ra[:,b]+r[a,b]))[:,None]
    return w
if __name__=="__main__":
    rng=np.random.default_rng(5)
    # normalisation check
    n=3
    while True:
        q=np.array([2.,-3.,2.]);X=rng.normal(size=(3,3));P0=rng.normal(size=3);P1=P0+.3*rng.normal(size=3); r,_,P2,M2=setup(q,X,P0,P1);P=[P0,P1,P2];break
    def VKLM(p):
        ra=np.linalg.norm(p[:,None]-X[None],axis=2);h=1/ra;k=[q*x for x in P]
        L=[1-h@(k[(I+1)%3]*k[(I+2)%3]/q) for I in range(3)];m0=-.5*sum(x.sum() for x in k)
        return np.array([h@q]+[h@x for x in k]+L+[m0+.5*h@(k[0]*k[1]*k[2]/q**2)])
    p=np.array([[.7,-.4,1.1]]);e=1e-5;I=np.eye(3)
    g=np.array([(VKLM(p+e*I[i])-VKLM(p-e*I[i]))[:,0]/(2*e) for i in range(3)]).T;v=VKLM(p)[:,0]
    rhs=v[0]*g[7]-v[7]*g[0]+.5*sum(v[1+i]*g[4+i]-v[4+i]*g[1+i] for i in range(3))
    dw=np.array([(omega(q,X,P,r,p+e*I[i])-omega(q,X,P,r,p-e*I[i]))[0]/(2*e) for i in range(3)])
    curl=np.array([dw[1,2]-dw[2,1],dw[2,0]-dw[0,2],dw[0,1]-dw[1,0]]); c=(rhs@curl)/(curl@curl); print("curl check: ratio",rhs/curl)
    for n in (2,3,4):
        best=0;cnt=0
        for t in range(60000):
            q=rng.integers(-4,5,n).astype(float);q[-1]=1-q[:-1].sum()
            if (q==0).any(): continue
            X=rng.normal(size=(n,3))*10**rng.uniform(-2,1);P0=rng.normal(size=n);P1=P0+.3*rng.normal(size=n) if t%2 else rng.normal(size=n)
            r,_,P2,M2=setup(q,X,P0,P1)
            if np.linalg.eigvalsh(M2).min()<=0: continue
            P=[P0,P1,P2];p=points(X,rng,300);ZV,I4,ra,V=fields(q,X,P,p)
            ok=ra.min(1)>1e-2*r.min()
            w=c*omega(q,X,P,r,p);R=((w**2).sum(1)/I4)[ok];cnt+=1;best=max(best,R.max())
        print(n,"M>0 cases",cnt,"max |omega|^2/I4 =",round(best,4))
