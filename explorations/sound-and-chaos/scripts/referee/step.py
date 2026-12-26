import numpy as np;from core2 import *
import sys
sg=lambda z:1/(1+np.exp(-np.clip(z,-500,500)))
def family(n,beta,t,a,eps,wd,N,Delta=None):
    """u ~ eps then ->d on [l1,l2], K drops AFTER u has risen; everything smooth and strictly positive"""
    d=n+1;k=n-1;Delta=Delta or 1.
    l1=0.; L=(1-np.exp(-t))/beta; l2=L
    l0=l1-14.; lend=l2+ (t+np.log(1/beta))/d+10
    # nonuniform grid: fine near layers
    dens=lambda l:1+30*np.exp(-((l-l1)/(8*wd+.5))**2)+30*np.exp(-((l-l2)/(8*wd+.5))**2)+ 8*(l>l2)+60*np.exp(-((l-l2-(np.log(1/beta)-t)/d)/.6)**2)
    g=np.linspace(l0,lend,200001);w=cum(dens(g),g);l=np.interp(np.linspace(0,w[-1],N),w,g)
    def U(l): return eps*sg(2*Delta*(l-l1+3))*(1) +(d-eps)*sg((l-l1)/wd)*sg(-(l-l2)/wd)
    def LK(l): return np.log(eps*1e-3+sg(-(l-l1-14*wd)/wd))
    return l,U,LK
def run(n,beta,t,a,eps,wd,N):
    l,U,LK=family(n,beta,t,a,eps,wd,N);h=1e-5
    # shift amplitude: locate horizon so that growth t is achieved: horizon where x normalises to R(l1)=beta
    der=lambda F,l:(F(l+h)-F(l-h))/(2*h)
    # choose l_h by bisection so that tau at l2 equals t (x(l2)=1-e^-t)
    lo,hi=0.,l[-1]-1e-9; 
    lo=(1-np.exp(-t))/beta
    for _ in range(45):
        mid=.5*(lo+hi); g=l[l<mid]; g=np.append(g,mid)
        b=solve(g,U(g),LK(g),a,n); xx=np.interp((1-np.exp(-t))/beta,g,b['x'])
        if xx>1-np.exp(-t): lo=mid
        else: hi=mid
    return analyse(g,U(g),der(U,g),LK(g),der(LK,g),a,n)
if __name__=='__main__':
  for n,a in [(2,.5),(3,.3),(4,.4)]:
    ts=2*a/(1-a); td=2*a/(n*(1+a)); tr=2*a/(n-a); bd=np.exp(-ts)
    print('n',n,'a',a,'bound',round(bd,6),'t*',round(ts,4),'t_rho',round(tr,4),'t_det',round(td,4))
    for beta,eps,wd in [(.1,1e-2,.1),(.03,3e-3,.05),(.01,1e-3,.03),(.003,3e-4,.02)]:
      for N in (8000,24000):
        # critical t for each criterion by bisection
        out=[]
        for key in ('neg','F','det'):
            lo,hi=.02*ts,1.6*ts
            for _ in range(13):
                m=.5*(lo+hi);z=run(n,beta,m,a,eps,wd,N)
                ok=z['neg']==0 and (key=='neg' or z[key]>0)
                if ok: lo=m;rat=z['ratio']
                else: hi=m
            out.append((round(lo,4),round(rat,6)))
        print('  beta',beta,'eps',eps,'N',N,'t_c, delta/d :hom',out[0],' chi_rho>0',out[1],' convex',out[2],flush=True)
