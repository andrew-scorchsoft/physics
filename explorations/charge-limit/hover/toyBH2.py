# spherical hairy non-extremal holes: map in (rh, phi_h): mu,T,Q,M,S and potential ratio. A=0 at the horizon.
from toy import rhs
import numpy as np, sys
from scipy.integrate import solve_ivp
def sh(rh,A1,p,q,m2,R=40.):
    f1=rh*(3-A1**2-2*m2*p*p)+1/rh
    if f1<=0: return None
    x=1e-6*rh; r=rh+x; y=[p+m2*p/f1*x,m2*p/f1,A1*x,A1,f1*x,0.]
    ev=lambda r,y,*a:y[0]; ev.terminal=True; e2=lambda r,y,*a:y[4]-1e-3*f1*x; e2.terminal=True; e3=lambda r,y,*a:abs(y[0])-3*max(p,.05); e3.terminal=True
    return solve_ivp(rhs,(r,R),y,args=(q,m2),method='LSODA',rtol=1e-9,atol=1e-14,events=(ev,e2,e3)),f1
def C(rh,A1,p,q,m2):
    try: o=sh(rh,A1,p,q,m2)
    except Exception: return 1
    if o is None: return 1
    return -1 if len(o[0].t_events[0]) else 1
def sol(rh,p,De,q,ng=80):
    m2=De*(De-3); Am2=3+1/rh**2-2*m2*p*p
    if Am2<=0: return []
    Am=np.sqrt(Am2); g=Am*(1-np.geomspace(1e-7,.7,ng)[::-1]); c=[C(rh,x,p,q,m2) for x in g]; k=[i for i in range(ng-1) if c[i]==1 and c[i+1]==-1]; out=[]
    for i in k[:1]:
        lo,hi=g[i],g[i+1]
        for _ in range(50):
            mid=.5*(lo+hi)
            if C(rh,mid,p,q,m2)==-1: hi=mid
            else: lo=mid
        o,f1=sh(rh,hi,p,q,m2); y=o.y[:,-1]; r=o.t[-1]; h=np.exp(y[5]); rho=r*r*y[3]/np.sqrt(h); mu=y[2]/np.sqrt(h)+rho/r; T=f1/(4*np.pi*np.sqrt(h)); M=.5*r*(1+r*r+rho**2/r**2-y[4]); K=0
        out.append((mu,T,rho,M,o.y[0].max(),1-hi/Am,rh*rh*hi))
    return out
if __name__=='__main__':
    De=float(sys.argv[1]); q=De*float(sys.argv[2])
    for rh in map(float,sys.argv[3].split(',')):
        for p in (.01,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.6,.7,.8,1.):
            for s in sol(rh,p,De,q): print('rh %.4f phi_h %.2f mu %.5f T %.5f Q %.5f M %.5f phimax %.4f ext %.2e Qhole %.4f'%((rh,p)+s),flush=True)
