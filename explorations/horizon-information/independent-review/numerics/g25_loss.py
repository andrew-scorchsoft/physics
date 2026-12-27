"""G25 loss theorem with a different geodesic formulation: w=1/vdot obeys w'=y+m/r^2 and
y'=(w-F/w)/2, so no m_v appears and step shells are exact.  Fixed-step RK4 in rescaled
variables, batch over many pulse shapes, then Nelder-Mead over shell positions/weights."""
import numpy as np
from scipy.optimize import minimize
j=.5; WD=1.5e-4
def Tstar(al,C,mu,pos,wt,eps=1e-4):
    """pos,wt (batch,K): shells of weight wt (sum<=1) at rescaled advanced time pos=alpha*(v-v0)/1 (in units of proper-time-ish).
    integrate in y with state (w,tau,v): dy/dtau>0 monotone; variable s=log y"""
    b=j*np.sqrt(1-al*al); nb=len(pos); st=np.zeros((nb,3)); st[:,0]=al*(1+C)
    def rhs(s,q):
        y=np.exp(s); r=b-y; V=q[:,2]
        m=al*al*mu*(wt*(1/(1+np.exp(np.clip(-(V[:,None]-pos)/WD,-500,500))))).sum(1)
        F=al*al-y*y-2*m/r; w=q[:,0]; yd=(w-F/w)/2
        o=np.empty_like(q); o[:,1]=y/yd; o[:,0]=(y+m/r**2)*y/yd; o[:,2]=al/w*y/yd; return o
    s0,s1=np.log(C*al),np.log(b-eps)
    # grid: cluster at early s (shell passes) and near r=0
    g=np.r_[s0+(np.linspace(0,1,2200)**2)*(np.log(b/2)-s0),np.log(b-np.geomspace(b/2,eps,900))[1:]]
    for a,c in zip(g[:-1],g[1:]):
        h=c-a; k1=rhs(a,st);k2=rhs(a+h/2,st+h/2*k1);k3=rhs(a+h/2,st+h/2*k2);k4=rhs(c,st+h*k3); st=st+h/6*(k1+2*k2+2*k3+k4)
    return np.log((b-eps)/(C*al))-st[:,1]
if __name__=='__main__':
    rng=np.random.default_rng(2)
    for C in (1.1,2.,5.):
        for mu in (.25,3.):      # .25=b0/2 critical
            bound=np.log(1+mu/(2*j*C*(1+C))); row=[]
            for al in (1e-1,1e-2,1e-3,1e-4):
                if C*al>.4: continue
                K=4; pos=np.r_[np.full((1,K),.0015),np.full((1,K),1e4),rng.exponential(.3,(25,K))+.0015]; wt=np.vstack([np.eye(K)[:1],np.eye(K)[:1],rng.dirichlet(np.ones(K),25)])
                L=Tstar(al,C,mu,pos,wt); 
                f=lambda p:-Tstar(al,C,mu,np.abs(p[None,:3])+.0015,(np.exp(p[3:6])/np.exp(p[3:6]).sum())[None])[0]
                o=minimize(f,np.r_[rng.random(3)*.1,rng.normal(size=3)],method='Nelder-Mead',options=dict(maxfev=90)) if al==1e-3 else None
                row.append((al,L[0],L.max(),L.min(),L[1],-o.fun if o else np.nan))
            print('C=%g mu=%g bound %.6f'%(C,mu,bound),*['| al=%.0e early shell %.6f, max %.6f, min %.1e, late shell %.1e, optimised %.6f'%t for t in row],flush=True)
