"""Numerics for the reduced test. In an outer layer let L solve dL/dtau = (1-L P/n)(rn+ra) - L [2a-4n-N/n+((z-v)/n) rn], L = n/P at the corner.
If T1 cos^2 t > 0 where P>0, and 1-L P/n > 0 where P<=0, then H1>0 (argument in REFEREE.md)."""
import numpy as np
from scipy.integrate import solve_ivp
from explore import aux, core
def g(X,U,s):
    v,y,t,rho,L=U; z=rho+y/s; q,a,n,P,N,r,rn,ra,T1,T0=aux(v,y,t,z,s)
    return [z-v,2*y-(y+z)*n/q,(r/a-N/n*np.sin(2*t))/q,2*rho,((1-L*P/n)*(rn+ra)-L*(2*a-4*n-N/n+(z-v)/n*rn))/q]
if __name__=='__main__':
  for s,x in((1.,1/3),(1.,.34),(1.,.1),(1.,.2),(1.,.45),(1.,.6),(1.,.9),(.8,1/3),(.5,1/3),(.4,.3),(.2,.1),(.05,.02)):
      c=core(s,x); res=[]
      for X in np.linspace(-6,c.t[-1]-1e-6,60):
          v,y,t=c.sol(X)[:3]; rho=y/x-y/s; q,a,n,P,N,*_=aux(v,y,t,y/x,s)
          e=lambda X,U,*A:U[1]
          e.terminal=True
          e2=lambda X,U,*A:U[2]-aux(U[0],U[1],U[2],U[3]+U[1]/s,s)[-1]
          e2.terminal=True;e2.direction=1
          o=solve_ivp(g,(0,20),[v,y,t,rho,n/P],args=(s,),events=(e,e2),rtol=1e-9,atol=1e-14,max_step=.05)
          v,y,t,rho,L=o.y; q,a,n,P,N,r,rn,ra,T1,T0=aux(v,y,t,rho+y/s,s); p=P>0; T=T1/(2*y+2*n*n); h=1-L*P/n
          res.append((T[p].min(),h[~p].min() if (~p).any() else 9,h[~p].max() if (~p).any() else 0,L.min(),L.max(),(-P/n).max()))
      R=np.array(res); print('s %.2f x %.3f: least T1/(b+n^2) where P>0 %.3f; least 1-L P/n where P<=0 %.4f (max %.2f); L in [%.3f,%.3f]; max -P/n %.3f'%(s,x,R[:,0].min(),R[:,1].min(),R[:,2].max(),R[:,3].min(),R[:,4].max(),R[:,5].max()),flush=True)
