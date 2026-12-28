# Spherical star -> AdS2xS2, gauge ds2=-h dt2+drho2/h+R^2 dOmega. Independent referee code.
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rBF(D,q):
    m2=D*(D-3); a=6*m2-3*q*q+9; b=m2-q*q+3
    d=b*b-a
    if d<0 or a==0: return None
    return tuple(np.sqrt(v) if v>0 else np.nan for v in sorted(((-b-np.sqrt(d))/(2*a),(-b+np.sqrt(d))/(2*a))))
def nu2(D,q,r):
    m2=D*(D-3); L2=r*r/(1+6*r*r); E2=(1+3*r*r)/r**2
    return 0.25+m2*L2-q*q*E2*L2**2
def rhs(x,y,m2,q):
    p=np.exp(x); h,H,R,S,A,B,f,F=y   # H=h',S=R',B=A',F=phi'
    qa=q*q*A*A
    dh=H; dR=S; dA=B; df=F
    dS=-2*R*(F*F+qa*f*f/h**2)
    dB=2*q*q*A*f*f/h-2*S/R*B
    dH=6+2*B*B+8*qa*f*f/h-4*m2*f*f-2*S/R*H
    dF=(m2*f-qa*f/h)/h-(2*S/R+H/h)*F
    return p*np.array([dh,dH,dR,dS,dA,dB,df,dF])
def start(D,q,f0,A0,p0=1e-3):
    m2=D*(D-3)
    f2=(m2-q*q*A0**2)*f0/6; A2=2*q*q*A0*f0**2/6
    H2=(6+8*q*q*A0**2*f0**2-4*m2*f0**2)/6
    S3=-2*q*q*A0**2*f0**2
    p=p0
    return [1+H2*p*p,2*H2*p,p+S3*p**3/6,1+S3*p*p/2,A0+A2*p*p,2*A2*p,f0+f2*p*p,2*f2*p]
def run(D,q,f0,A0,xmax=30,dense=False,rtol=1e-11):
    m2=D*(D-3)
    e1=lambda x,y,*a:y[3]        # R'=0 -> closes
    e1.terminal=True
    def e2(x,y,*a):
        p=np.exp(x); S=y[3]; R=y[2]; d=rhs(x,y,m2,q); g=p*S/R
        return min(g-0.3,(p*S+p*d[3])/R-g*g)
    e2.terminal=True
    e3=lambda x,y,*a:abs(y[6])-30*f0-1; e3.terminal=True
    s=solve_ivp(rhs,(np.log(1e-3),xmax),start(D,q,f0,A0),args=(m2,q),method='DOP853',rtol=rtol,atol=1e-14*0+1e-30,events=[e1,e2,e3],dense_output=dense)
    side=-1 if len(s.t_events[0]) else (1 if s.t_events[1].size or s.t_events[2].size else 0)
    return side,s

def crit(D,q,f0,lo,hi,n=60):
    """bisect A0 between closing (side -1) at lo and opening (+1) at hi"""
    for _ in range(n):
        mid=.5*(lo+hi)
        if mid in(lo,hi): break
        if run(D,q,f0,mid)[0]>0: hi=mid
        else: lo=mid
    return lo,hi
def info(D,q,f0,A0):
    sd,s=run(D,q,f0,A0)
    x=s.t; p=np.exp(x); g=p*s.y[3]/s.y[2]
    i=np.argmin(np.abs(g[3:]))+3
    # throat fit point: where |R'rho/R| minimal
    # scan plateau
    return s,g
