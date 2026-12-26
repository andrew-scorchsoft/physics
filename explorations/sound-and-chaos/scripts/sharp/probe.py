import numpy as np, adversary as A
from adversary import *
def sample(rng):
        n=int(rng.choice([2,2,3,4]));d=n+1;k=n-1
        L=rng.uniform(1,25);par=[]
        for _ in range(rng.integers(1,4)):
            a=rng.uniform(-3,L);b=a+rng.exponential(L/2);wd=rng.uniform(.05,1)
            par.append((rng.choice([1,d])*rng.uniform(0,1.2),a,b,wd))
        H=1+rng.choice([rng.uniform(0,.6),rng.uniform(0,1.2)])*d/k
        return n,L,par,H,rng.uniform(-3,min(L,4)),rng.uniform(1,5)
def build(P,N):
    n,L,par,H,l1,p=P;d=n+1;k=n-1;l=np.linspace(-9,L,N)
    u=1e-4*logistic((d+1)*l)
    for am,a,b,wd in par:u=u+am*logistic((d+1)*(l-a))*logistic((b-l)/wd)
    c=1+(H-1)*np.exp(-p*np.logaddexp(0,k*(l-l1)));c/=c[-1];w=-np.gradient(np.log(c),l)
    x,R,lq=solve(n,l,u,c);return n,l,u,c,w,x,R
def trial(n,l,u,c,w,x,R):
    d=n+1;k=n-1;H=c[0];al=k*(H-1)/d;m=lambda y:(y[1:]+y[:-1])/2
    t1=2*al/(1-al);tau=-np.log(np.maximum(1-x,1e-300));eta=np.where(tau<t1,1-(1-al)*tau/2,(1-al)*np.exp(-np.maximum(tau-t1,0)/2))
    S=c*(k+u+w);et=np.where(tau<t1,-(1-al)/2,-eta/2)
    # E/(nC_h)= kH - S(1)eta(1)^2 + int (2 eta etadot S+2uc etadot^2) dtau
    F=2*eta*et*S+2*u*c*et**2
    return k*H+np.sum(m(F)[:-1]*np.diff(tau)[:-1])
def fe_trial(n,l,u,c,w,x,R):
    k=n-1;d=n+1;al=k*(c[0]-1)/d;m=lambda y:(y[1:]+y[:-1])/2
    t1=2*al/(1-al);tau=-np.log(np.maximum(1-x,1e-300));eta=np.where(tau<t1,1-(1-al)*tau/2,(1-al)*np.exp(-np.maximum(tau-t1,0)/2));eta[-1]=0
    S=c*(k+u+w);AA=m(S);kp=2*m(u)*m(c)*(1-m(x))/m(R)/np.diff(l)
    return k*c[0]*eta[0]**2-S[-1]*eta[-1]**2+np.sum(AA*np.diff(eta**2)+kp*np.diff(eta)**2)
rng=np.random.default_rng(1);k_=0;res=[]
for i in range(6000):
    P=sample(rng);n=P[0]
    if (n-1)*(P[3]-1)/(n+1)>=1:continue
    s=build(P,1200)
    if (n-1)*(s[3][0]-1)/(n+1)>=1:continue
    if lowest(*s)==0 and s[6][-1]<.999*bound(n,s[3][0]):
        row=[n,round(s[3][0]-1,3),'umax %.2f uend %.2f lamend'%(s[2].max(),s[2][-1])]
        for N in (1200,12000,120000):
            s=build(P,N);row+=[(N,'neg',lowest(*s),'ratio %.4f'%(s[6][-1]/bound(n,s[3][0])),'Etrial %.4f %.4f'%(trial(*s),fe_trial(*s)),'last-cell f %.1e dl/R.. %.2e'%(1-s[5][-2],s[6][-1]))]
        res.append(row)
        if len(res)>=7:break
for r in res:print(*r,sep='\n   ')
