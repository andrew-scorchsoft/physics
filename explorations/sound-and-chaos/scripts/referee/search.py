import numpy as np,sys;from core2 import *
from scipy.interpolate import PchipInterpolator as P
from scipy.optimize import differential_evolution as DE
nk=7;BEST=[9.]
def state(p,n,a,N=700):
    # last-region profile: knots in l from -Lg to 0 ; log10 u and logK slopes
    L=np.exp(p[0]); gap=np.exp(np.r_[p[1:nk]]);xk=np.r_[0,np.cumsum(gap)];xk=(xk/xk[-1]-1)*L
    lu=p[nk:2*nk]; dk=p[2*nk:3*nk]
    U=P(xk,lu);Kp=P(xk,dk)
    g=np.r_[np.linspace(xk[0]-9,xk[0],N//5)[:-1]]
    dens=np.unique(np.r_[np.linspace(-L,0,N//2)]+0.)
    near=-np.geomspace(1e-4,min(L,12.),N//3)[::-1]
    loc=np.concatenate([np.linspace(x-.5,x+.5,N//20) for x in xk]); loc=loc[(loc>-L)&(loc<0)]
    l=np.unique(np.r_[g,dens,near,loc,0.]); l=l[np.r_[True,np.diff(l)>1e-9]]
    s=l<xk[0]; ln=np.log(10)
    u=np.where(s,10**(lu[0])*np.exp(2*(l-xk[0])),10**U(np.maximum(l,xk[0])))
    up=np.where(s,2*u,u*ln*U.derivative()(np.maximum(l,xk[0])))
    lk=np.where(s,dk[0],Kp(np.maximum(l,xk[0]))); kap=np.where(s,0,Kp.derivative()(np.maximum(l,xk[0])))
    return l,u,up,lk,kap
def obj(p,n,a,key,N=700):
    try: z=analyse(*state(p,n,a,N),a,n)
    except Exception: return 10.
    if z['neg']or not np.isfinite(z['ratio']): return 5.
    if key!='neg' and z[key]<=0: return 5.
    if N<2000:
        val=np.log(z['ratio'])/a
        if val<BEST[0]-1e-3 or np.random.rand()<.02:
            v2=obj(p,n,a,key,3000)
            if v2>=5 or abs(v2-val)>.02: return 5.
            BEST[0]=min(BEST[0],val)
        return val
    return np.log(z['ratio'])/a
if __name__=='__main__':
  for n,a in [(2,.2),(2,.5),(4,.3)]:
    d=n+1
    bd=[(-1,3.5)]+[(-2.5,2.5)]*(nk-1)+[(-4,.8)]*nk+[(-14,6)]*nk
    print('n',n,'a',a,'ClaimA',-2/(1-a),'step chi',-2/(n-a),'step det',-2/(n*(1+a)),'RN',-np.log(1+d*a/(2*n))/a,flush=True)
    for key in ('neg','F','det'):
      for seed in (1,2):
        x0=np.r_[np.log(1.),np.zeros(nk-1),-4*np.ones(nk),np.zeros(nk)]
        BEST[0]=9.;r=DE(obj,bd,args=(n,a,key),maxiter=int(sys.argv[1]),popsize=5,seed=seed,tol=1e-9,x0=x0,polish=False,mutation=(.3,.9),recombination=.8)
        z=analyse(*state(r.x,n,a,12000),a,n)
        print('  ',key,'min ln(delta/d)/a =%.4f'%r.fun,'| refined grid: %.4f'%(np.log(z['ratio'])/a),'neg',z['neg'],'F %.4f det %.4f'%(z['F'],z['det']),flush=True)
        np.save(f'opt_{n}_{a}_{key}_{seed}.npy',r.x)
