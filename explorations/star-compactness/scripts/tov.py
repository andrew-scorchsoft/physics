# Stars with eps=e0+p/c2 above a surface density e0=1 (G=c=1), and random piecewise c_s^2<=c2max EoS.
import numpy as np
from scipy.integrate import solve_ivp
def star(pc,knots,c2):  # knots: pressures where c2 changes, optional density jumps
    P=np.r_[0,knots[0]];J=knots[1]
    E=[1.];
    for i in range(len(P)-1): E.append(E[-1]+(P[i+1]-P[i])/c2[i]+J[i])
    def eps(p):
        i=np.searchsorted(P,p,side='right')-1; i=max(i,0); return E[i]+(max(p,0)-P[i])/c2[i]
    def rhs(r,y):
        p,m=y;e=eps(p); return [-(e+p)*(m+4*np.pi*r**3*p)/(r*(r-2*m)),4*np.pi*r*r*e]
    ev=lambda r,y:y[0]; ev.terminal=True
    r0=1e-4;s=solve_ivp(rhs,(r0,50),[pc,4*np.pi/3*r0**3*eps(pc)],events=ev,rtol=1e-8,atol=1e-11,max_step=.02)
    return s.y[1,-1],s.t[-1]
def seq(knots,c2,ps):
    a=np.array([star(p,knots,c2) for p in ps]);M,R=a.T;C=M/R
    k=np.where(np.diff(M)<0)[0]; k=k[0] if len(k) else len(M)-1
    return M,R,C,k
if __name__=='__main__':
    ps=np.geomspace(.02,60,45)
    for c in (1/3,.5,1.):
        M,R,C,k=seq((np.array([]),[]),[c],ps)
        print('c2=%.3f  C at max mass %.4f (pc=%.2f)  largest C on whole sequence %.4f (pc=%.2f)'%(c,C[k],ps[k],C.max(),ps[C.argmax()]))
    rng=np.random.default_rng(1);best=0
    for t in range(12):
        kn=np.sort(rng.uniform(.02,1.5,2));j=rng.choice([0,0,.3,1.],2);c2=rng.uniform(.1,1,3)
        M,R,C,k=seq((kn,j),c2,np.geomspace(.02,20,22));best=max(best,C[:k+1].max())
    print('12 random causal EoS: largest C on first stable branch %.4f'%best)
