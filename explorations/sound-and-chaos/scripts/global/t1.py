# (1) independent check of (*) on Gravity05 family m=3 (fast) with FINITE trials, by scipy ODE; and dilation identity
import numpy as np
from scipy.integrate import solve_ivp,quad
n,d,c=2,3,0.4
for m in (3,1):
    Ch=1/(1/d-c/(d+2*m)); A=2*np.sqrt(n/m)
    phi=lambda b:A*np.arcsin(np.sqrt(c)*b**m)
    q0=lambda b:1/(1-c*b**(2*m)); f=lambda b:1-Ch*(b**d/d-c*b**(d+2*m)/(d+2*m))
    phib=lambda b:A*np.sqrt(c)*m*b**(m-1)/np.sqrt(1-c*b**(2*m))
    def Ub(b):
        q=q0(b); u=b*b*phib(b)**2/(2*n); r=q*f(b)/b**d
        return -n*q*b**d*(Ch+(d-u)*r)
    U=lambda p:Ub((np.sin(p/A)/np.sqrt(c))**(1/m))
    # E functional, r_true at eps with q(0)=1; boundary term for alternate m=1 (W=0): E=3[eps^-3+phi^2/(4eps^3)-q0^2-type r]
    def En(P,Pb,eps=2e-3):
        s=solve_ivp(lambda b,y:[b*Pb(b)**2/(2*n), U(P(b))*np.exp(-y[0])/(n*b**(d+1))+d*b**(-d-1)],[eps,1],[0,0],rtol=1e-11,atol=1e-11,method='DOP853')
        rDP=-(s.y[1,-1]-(eps**-d-1))          # -int X/(n q')
        p0=P(eps); ct= p0**2/(4*eps**3) if m==1 else 0
        return d*(eps**-d+ct-rDP)
    print('m',m,'Ch',Ch,'E[bg]',En(phi,phib),'bald d=',En(lambda b:0*b+1e-12,lambda b:0*b))
    for a in (0.9,0.7,0.4,0.1):
        y=a; pred=a**d*(Ch+d*q0(y)*f(y)/y**d)
        print(' a',a,'dilation numeric %.7f  formula %.7f  C0-that %.5f'%(En(lambda b:phi(a*b),lambda b:a*phib(a*b)),pred,Ch-pred))
