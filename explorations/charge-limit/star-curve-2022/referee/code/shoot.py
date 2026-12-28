import numpy as np,sys
from scipy.integrate import solve_ivp
from bs import *
def ser(psi0,b0,e,r=1e-3):
    Y=np.array([0,1,psi0,0,b0,0,0.]);f=rhs(Y[:,None],e)[:,0]
    Yo=Y+r*f; Yo[1]-=(LAM/2+AL*(b0*b0*psi0**2+1-np.exp(-psi0**2)))/3*r*r; Yo[2]+=f[3]*r*r/2
    Yo[4]+=(f[5]-f[6]*b0)*r*r/2; return Yo
def shoot(psi0,b0,e,L=200,rmax=80,dense=False,rtol=1e-11):
    ev=[lambda t,y:y[0]-rmax,lambda t,y:y[2],lambda t,y:y[1]+.5 if False else y[1],lambda t,y:y[2]-psi0*1.5-.2]
    for q in ev:q.terminal=True
    s=solve_ivp(lambda t,y:rhs(y[:,None],e)[:,0],(1e-3,L),ser(psi0,b0,e),method='DOP853',rtol=rtol,atol=1e-13,events=ev,dense_output=dense)
    return s,[len(x)>0 for x in s.t_events]
def find(psi0,lo,hi,e,**k):
    # b0 larger -> psi crosses zero
    for i in range(60):
        m=.5*(lo+hi);s,ev=shoot(psi0,m,e,**k)
        if ev[1]: hi=m
        else: lo=m
        if hi-lo<1e-15*m:break
    return .5*(lo+hi)
