# merger charge q_c(Delta): F=0, dF/dPhi0=0, dF/dA0=0
from star import *
from scipy.optimize import fsolve
import sys
def F(P0,a,x,D,R):   # a = q A0/Delta , x=q/Delta
    q=x*D; s=shoot(P0,a*D/q,q,D,R=R,tol=1e-12)
    if s.status!=0: raise ValueError('event %s r=%.3f'%(s.status,s.t[-1]))
    y=s.y[:,-1]; r=s.t[-1]
    return (D*y[4]+r*y[5])*r**(3-D)/P0
def G(v,D,R,e=2e-4):
    P,a,x=v; f=lambda p,b:F(p,b,x,D,R)
    return [f(P,a),(f(P+e,a)-f(P-e,a))/(2*e),(f(P,a+e)-f(P,a-e))/(2*e)]
if __name__=="__main__":
    v=[float(t) for t in sys.argv[1:4]]
    for D in [float(t) for t in sys.argv[4].split(',')]:
      for R in [float(t) for t in sys.argv[5].split(',')]:
        try:
            sol,info,ier,msg=fsolve(G,v,args=(D,R),full_output=True,xtol=1e-9)
            print('D',D,'R',R,'Phi0 %.5f qA0/D %.5f q_c/D %.6f'%tuple(sol),'res',np.abs(info['fvec']).max(),ier,flush=True)
            if ier==1: v=list(sol)
        except ValueError as ex: print(D,R,ex,flush=True)
