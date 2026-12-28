from e5 import *
from scipy.optimize import brentq
fast('deep_reddn_0.57',.57,rM(4.4958),(7,8,9)); fast('deep_main_0.66',.66,rM(25.084),(7,8,9))
# independent python shooting (DOP853, different variables) of ordinary stars: bisect w at fixed s0
def star(q,s0,w0,r1):
    g=10*q
    def cls(w):
        b0=10*w/g; r=1e-3; m2=100.
        y=[s0+(m2-g*g*b0*b0)*s0*r*r/6,(m2-g*g*b0*b0)*s0*r/3,b0+g*g*b0*s0*s0*r*r/6-b0*(g*b0*s0*r)**2/8,g*g*b0*s0*s0*r**3/3,1+r*r-r*r*(m2+g*g*b0*b0)*s0*s0/12]
        def f(r,y):
            s,p,h,E,N=y; dl=r/4*(p*p+(g*h*s/N)**2); dN=(1-N)/r+3*r-r/4*(N*p*p+m2*s*s+(g*h*s)**2/N+(E/r**2)**2)
            return [p,(m2-(g*h)**2/N)*s/N-p*(2/r+dN/N+dl),E/r**2-h*dl,(r*g*s)**2*h/N,dN]
        e1=lambda r,y:y[0];e2=lambda r,y:y[1]-1e-9 if r>.05 else -1.
        e1.terminal=e2.terminal=True
        z=solve_ivp(f,(r,r1),y,method='Radau' if 0 else 'DOP853',rtol=1e-12,atol=1e-15,events=(e1,e2)); return z
    a,b=w0*(1-3e-5),w0*(1+3e-5); ka=len(cls(a).t_events[0])>0;kb=len(cls(b).t_events[0])>0
    if ka==kb: return None
    for _ in range(46):
        m=(a+b)/2
        if (len(cls(m).t_events[0])>0)==ka:a=m
        else:b=m
    z=cls(a); r=z.t[-1];E=z.y[3,-1];N=z.y[4,-1]; return m,10*r/2*(1+r*r-N+E*E/(4*r*r)),2.5*E/q
for f,q,row in (('main_0.60',.6,60),('main_0.68',.68,60),('main_0.70',.7,60),('main_0.72',.72,70),('main_0.75',.75,60),('reddn_0.58',.58,60)):
    a=load('../out/'+f+'.txt')[row]; print(f,'C code s0 %.8f w %.8f M %.6f N %.6f Nmin %.1e'%tuple(a[[0,1,2,3,5]]),'| python',star(q,a[0],a[1],8.),flush=True)
