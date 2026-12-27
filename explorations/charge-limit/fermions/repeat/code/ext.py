# vacuum exterior leaving the AdS2xR2 throat, parameter alpha. State u=(t,s,c,A,rho=1/R) ; autonomous
import numpy as np
from scipy.integrate import solve_ivp
def rhs(y,u):  # tau,sig,chi,t,s,c,A,E2
    t,s,c,A,e2,Ri=u[3],u[4],u[5],u[6],u[7],np.exp(-2*u[1]);th=t+s+c;E1=A*A*Ri;E2=e2*e2
    return [t,s,c,-t*th-Ri+3+E1+E2,-s*th-Ri+3+E1-E2,-c*th+3-E1-E2,e2-A*t,-e2*(s+c)]
def fp(al):
    R=1/(6-al*al);return np.array([0,.5*np.log(R),0,al,0,0,2**-.5,al/2**.5])
def jac(al):
    # reduced variables without tau,chi
    u0=fp(al);J=np.zeros((8,8))
    for i in range(8):
        d=np.zeros(8);d[i]=1e-6;J[:,i]=(np.array(rhs(0,u0+d))-np.array(rhs(0,u0-d)))/2e-6
    return J
def aext(al,eps=1e-7,full=False):
    J=jac(al);w,V=np.linalg.eig(J)
    i=np.argmax(w.real);lam=w[i];v=V[:,i].real;v/=np.abs(v).max()
    out=[]
    for sg in (1,-1):
        u0=fp(al)+sg*eps*v
        ev=lambda y,u:u[1]-12;ev.terminal=True
        ev2=lambda y,u:u[1]+12;ev2.terminal=True
        ev3=lambda y,u:u[3]+u[4]+u[5]+1;ev3.terminal=True
        s=solve_ivp(rhs,(0,400),u0,method='DOP853',rtol=1e-11,atol=1e-12,events=[ev,ev2,ev3])
        u=s.y[:,-1]
        if u[1]>11: # a phys = A e^{tau} e^{sigma}... with rescaled C -> R : a=A(inf) sqrt(T)*sqrt(R/T)
            a=(u[6]+ (u[7]))*np.exp(u[1]) ; # a_inf=a+a' ; a'/sqrtT=E2
            out.append((a,np.exp(2*(u[1]-u[2])),s.y[6].max()))
    return w,out
if __name__=='__main__':
    for al in [.05,.2,.5,.8,1.,1.3,1.5,1.7,1.8,(10/3)**.5,1.9,2,2.1,2.2,2.3,2.4,2.44,2.449]:
        w,o=aext(al);print('%.4f'%al,'eig',np.round(np.sort_complex(w),4),[tuple(np.round(q,5)) for q in o])
