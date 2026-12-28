# Round star in an endless throat: solve as an autonomous BVP in proper distance. Own equations (checked in sym.py).
import numpy as np, sys
from scipy.integrate import solve_ivp, solve_bvp
def rhs(s,Y,q,m2):
    R,P,a,b,e,f,g=Y
    return np.array([P,-2*R*(g*g+b*b*f*f)+a*P,3-2*m2*f*f+4*b*b*f*f+e*e-2*a*P/R-a*a,q*e-a*b,2*q*b*f*f-2*P*e/R,g,(m2-b*b)*f-(a+2*P/R)*g])
s0=1e-3
def centre(f0,b0,q,m2):
    al=(3-2*m2*f0**2+4*b0**2*f0**2)/3; ee=2*q*b0*f0**2/3; f2=(m2-b0**2)*f0/3
    be=(q*ee-al*b0)/1
    return np.array([s0,1.,al*s0,b0+be*s0**2/2,ee*s0,f0+f2*s0**2/2,f2*s0])
def nu(r,q,m2):
    k2=6+1/r**2; return .25+m2/k2-q*q*(3+1/r**2)/k2**2, np.sqrt(k2)
def shoot(f0,b0,q,m2,S=40):
    ev=[lambda s,Y,*z:Y[1]-1e-9*0, lambda s,Y,*z:Y[5], lambda s,Y,*z:Y[0]-50]
    for v in ev: v.terminal=True
    ev[1].direction=-1
    return solve_ivp(rhs,(s0,S),centre(f0,b0,q,m2),args=(q,m2),method='DOP853',rtol=1e-11,atol=1e-13,events=ev)
def seed(f0,q,m2,lo,hi):
    # bisection in b0 between 'R turns over' and anything else
    def cls(b):
        r=shoot(f0,b,q,m2); return len(r.t_events[0])>0,r
    A=cls(lo)[0];B=cls(hi)[0]
    if A==B: return None
    for i in range(60):
        mid=(lo+hi)/2
        c,r=cls(mid)
        if c==A: lo=mid
        else: hi=mid
        if abs(hi-lo)<1e-15*hi: break
    return mid,r
def solve(q,m2,guess,S,tol=1e-9):
    s,Y,p=guess
    def bc(ya,yb,p):
        c=centre(p[0],p[1],q,m2); r=yb[0]; n2,k=nu(r,q,m2); n=np.sqrt(max(n2,0))
        d=ya-c; return np.array([d[0],d[1],d[2],d[3],d[4],d[5],d[6],yb[1],yb[6]+(.5+n)*k*yb[5]])
    return solve_bvp(lambda s,Y,p:rhs(s,Y,q,m2),bc,s,Y,p,tol=tol,max_nodes=200000)
