from f2 import *
import sys
# fine scan of H, T, ma for many s incl. theta near critical, with tighter tolerance, noise-free zone n>1e-4*s
for s in [1e-4,1e-3,.01,.03,.1,.2,1/3,.45,.6,.8,1]:
    mH=mT=mB=mTd=9;nm=0;ar=None
    for t in np.concatenate([np.linspace(.01,.99,50),[.999,.9999]]):
        R=star(t*s,s,dx=-3.5,tol=1e-12); a,n,K,v,y,z=[R[c] for c in ('a','n','K','v','y','z')]
        ok=n>2e-3*s; b=2*y+n*n
        T=(2*b+2*n*n*(1-b)*K-K*K*(a*a*b-4*a*a*n*n+2*n**4))/((b+n*n)*(1+K*K)); p=(R['ap']>0)&ok
        h=(R['H']*(z-v)/R['R']);  c=R['ma']/R['R']*n
        i=np.argmin(np.where(ok,h,9)); 
        if h[i]<mH: mH=h[i];ar=(round(t,3),round(R['x'][i],2),R['ap'][i]>0)
        nm=max(nm,n.max());mT=min(mT,T[p].min()); mB=min(mB,c[ok].min())
        neg=(~(R['ap']>0))&ok
        if neg.any(): mTd=min(mTd,c[neg].min())
    print('s=%.4f min H(z-v)/R %.4f at %s | min T(P>0) %.4f | min n*m_a/R %.4f, for P<0 %.4f | 1/(1+3s) %.4f nmax %.3f'%(s,mH,ar,mT,mB,mTd,1/(1+3*s),nm),flush=True)
