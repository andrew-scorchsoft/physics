# Delta->infinity at fixed x=q/q_W: charged dust, qB=m. sigma=m^2phi^2. k'=2x^2 sigma-2Pk/R, R''=kP-2R sigma, sigma=3/(2(x^2-1))-k^2/(2x^2); star edge where P=0 -> exact AdS2xS2 of radius R
import numpy as np
from scipy.integrate import solve_ivp
def r_dust(x):
    e=x*x-1;sg=lambda k:1.5/e-k*k/(2*x*x)
    f=lambda s,y:[y[1],y[2]*y[1]-2*y[0]*sg(y[2]),2*x*x*sg(y[2])-2*y[1]*y[2]/y[0]]
    s0=1e-5*np.sqrt(e);k1=2*x*x*sg(0)/3;ev=lambda s,y:y[1];ev.terminal=True;ev.direction=-1
    ev2=lambda s,y:sg(y[2]);ev2.terminal=False
    S=solve_ivp(f,(s0,200*np.sqrt(e)),[s0,1-sg(0)*s0**2,k1*s0],events=(ev,ev2),rtol=1e-12,atol=1e-14,method='DOP853')
    y=S.y[:,-1];C=y[1]**2+2*y[0]*y[1]*y[2]-1-3*y[0]**2+(y[0]*y[2]/x)**2  # constraint (-2 R^2 phi'^2 ->0; m2phi2-b=0)
    return y[0],len(S.t_events[0])>0,sg(y[2]),C,len(S.t_events[1])
if __name__=='__main__':
    for x in (1.0001,1.001,1.01,1.02,1.05,1.1,1.15,1.2,1.25,1.3,1.33,4/3,1.35,1.38,1.4,1.41):
        r,edge,s,C,n=r_dust(x);print('x=%.4f r=%.8f r/sqrt(x^2-1)=%.6f edge=%s sigma_edge=%.4g constraint=%.0e  fixed pt sqrt((x2-1)/(6-3x2))=%.6f'%(x,r,r/np.sqrt(x*x-1),edge,s,C,np.sqrt((x*x-1)/(6-3*x*x))))
