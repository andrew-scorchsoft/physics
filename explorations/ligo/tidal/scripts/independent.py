"""Second method: SciPy, radius as the variable, Hinderer's H and dH/dr (not the y equation), jump term added as a kick to H'.
Stability here is checked by the turning point of mass against central pressure, not the radial mode."""
import numpy as np
from scipy.integrate import solve_ivp
def star2(p,e,k,pc,rtol=1e-11,met='DOP853'):
    c=max(i for i in range(len(p)) if p[i]<pc); E=lambda i,P:e[i]+k[i]*(P-p[i]); ec=E(c,pc)
    r=1e-4/np.sqrt(ec); f=[4*np.pi/3*ec*r**3,pc-2*np.pi*r*r*(ec+pc)*(ec/3+pc),r*r,2*r]
    for i in range(c,-1,-1):
        def d(r,f):
            m,P,H,b=f; en=E(i,P); el=1/(1-2*m/r); nu=2*el*(m+4*np.pi*r**3*P)/r**2
            return [4*np.pi*r*r*en,-(en+P)*nu/2,b,-b*(2/r+el*(2*m/r**2+4*np.pi*r*(P-en)))-H*(-6*el/r**2+4*np.pi*el*(5*en+9*P+(en+P)*k[i])-nu*nu)]
        ev=lambda r,f:f[1]-p[i]; ev.terminal=True; ev.direction=-1
        s=solve_ivp(d,(r,r*50+5/np.sqrt(e[0])),f,method=met,rtol=rtol,atol=1e-16,events=ev,first_step=r*1e-2)
        if not len(s.t_events[0]): return None
        r=s.t[-1]; f=s.y[:,-1]; de=e[i]-(E(i-1,p[i]) if i else 0.)
        f[3]-=f[2]*4*np.pi*r*r*de/(f[0]+4*np.pi*r**3*p[i])
    m,_,H,b=f; C=m/r; y=r*b/H
    k2=8*C**5/5*(1-2*C)**2*(2+2*C*(y-1)-y)/(2*C*(6-3*y+3*C*(5*y-8))+4*C**3*(13-11*y+C*(3*y-2)+2*C*C*(1+y))+3*(1-2*C)**2*(2-y+2*C*(y-1))*np.log(1-2*C))
    return dict(M=m,R=r,C=C,k2=k2,L=2*k2/3/C**5,y=y)
