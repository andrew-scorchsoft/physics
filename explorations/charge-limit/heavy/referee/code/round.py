# Referee's own round problem: star at centre, exact extremal throat outside. Proper-distance autonomous form.
# unknowns y=(a1=alpha', b=A e^-alpha, E, R, R', f, f')
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
class P:
    def __init__(s,D,q): s.m2=D*(D-3); s.q=q; s.q2=q*q
    def rhs(s,l,y):
        a,b,E,R,Rp,f,fp=y; X=Rp/R; q2=s.q2; m2=s.m2
        return [3+E*E+4*q2*b*b*f*f-2*m2*f*f-a*a-2*a*X, E-a*b, 2*q2*b*f*f-2*X*E, Rp, a*Rp-2*R*(fp*fp+q2*b*b*f*f), fp, (m2-q2*b*b)*f-(a+2*X)*fp]
    def start(s,f0,b0,e=1e-3):
        q2=s.q2;m2=s.m2
        a2=(3+4*q2*b0**2*f0**2-2*m2*f0**2)/3   # alpha''(0)
        E1=2*q2*b0*f0*f0/3; f2=(m2-q2*b0**2)*f0/3
        R3=a2-2*q2*b0**2*f0**2                 # R'''(0): R''=(a2-2q2b2f2) l
        return [a2*e, b0+(E1-a2*b0)*e*e/2, E1*e, e+R3*e**3/6, 1+R3*e*e/2, f0+f2*e*e/2, f2*e]
    def run(s,f0,b0,L,dense=False,ev=True):
        def e1(l,y): return y[4]                 # R closes
        def e2(l,y): return y[0]*y[3]-3*max(1,y[3]) if False else y[4]-1.5   # opens
        def e3(l,y): return y[5]+1e-13
        e1.terminal=True; e2.terminal=True
        return solve_ivp(s.rhs,(1e-3,L),s.start(f0,b0),method='DOP853',rtol=1e-12,atol=1e-16,events=[e1,e2] if ev else None,dense_output=dense)
    def opens(s,f0,b0,L=60):
        y=s.run(f0,b0,L); 
        return +1 if len(y.t_events[1]) else (-1 if len(y.t_events[0]) else 0)
def nu2(D,q,r):
    k2=6+1/r**2; return .25+D*(D-3)/k2-q*q*(3+1/r**2)/k2**2
if __name__=='__main__':
    D,x=8.,1.02; p=P(D,D*x)
    for f0 in np.linspace(.15,.5,8):
        s=''
        for qb in np.linspace(m:=np.sqrt(p.m2)*1.0,9.5,24): s+={1:'O',-1:'c',0:'?'}[p.opens(f0,qb/p.q)]
        print(round(f0,3),s,flush=True)
