"""Leading-order growth rate of E G^2 for a bound state, with the mass built into the count kernel.
An element at z enters twice: it scatters the field itself (stop, -V/rho), and it changes the count in every
interval that spans it (jump, kappa=E D_z K=-(m/2 rho tau)J1(m tau)). Both are of order 1/rho."""
import numpy as np
from scipy.special import j1
from scipy.optimize import brentq
def rate(m,v,R,nx=36,nz=70,Tm=500.,dT=.05):
    f=lambda w2:(lambda k,kp:k*np.tan(k*R)-kp)(np.sqrt(w2-m*m+v),np.sqrt(m*m-w2)); lo=m*m-v+1e-9; hi=min(m*m-1e-12,m*m-v+(np.pi/2/R)**2-1e-9)
    w2=brentq(f,max(lo,1e-9),hi); w=w2**.5; k=np.sqrt(w2-m*m+v); kp=np.sqrt(m*m-w2); A2=1/(R+np.sin(2*k*R)/(2*k)+np.cos(k*R)**2/kp)
    x=(np.arange(nx)+.5)/nx*2*R-R; dx=2*R/nx; psi=np.sqrt(A2)*np.cos(k*x)
    T=(np.arange(int(Tm/dT))+.5)*dT; cut=np.exp(-(T/(Tm/3))**4)
    z=np.r_[(np.arange(nz//2)+.5)/(nz//2)*R, R+(np.arange(nz)+.5)/nz*24.]; dz=np.r_[np.full(nz//2,R/(nz//2)),np.full(nz,24./nz)]
    XX=np.abs(x[:,None]-x[None]); tot=stop=0
    kap={}
    for X in np.unique(np.round(XX,9)):
        s=T*T-X*X; t=np.sqrt(np.maximum(s,1e-12)); kap[X]=np.where(s>0,-m*j1(m*t)/(2*t),0)*cut
    for zi,dzi in zip(z,dz):
        J=np.zeros(4)
        for i in range(nx):
            a=abs(x[i]-zi)
            for j in range(nx):
                b=abs(x[j]-zi); K=kap[round(XX[i,j],9)] if round(XX[i,j],9) in kap else kap[min(kap,key=lambda q:abs(q-XX[i,j]))]
                i0=int((a+b)/dT); t=T[i0:]; l=t-a-b; l=np.maximum(l,0); KK=K[i0:]; p1=np.sin(w*(t-2*b)); p0=np.sin(w*(2*a-t)); q1=np.cos(w*(t-2*b)); q0=np.cos(w*(2*a-t))
                C=(p1-p0)/(2*w); Sg=-(q1-q0)/(2*w); c=np.cos(w*t)*l; s=np.sin(w*t)*l; W=psi[i]*psi[j]*v*v*dx*dx*dT/2
                J+=W*np.array([KK@(c+C),-(KK@(s-Sg)),-(KK@(s+Sg)),KK@(C-c)])
        st=v*A2*np.cos(k*zi)**2 if zi<R else 0
        tot+=2*dzi*((st+J[0])**2+J[1]**2+J[2]**2+J[3]**2); stop+=2*dzi*st*st
    return w2,stop/(2*w2),tot/(2*w2)
if __name__=="__main__":
    for kw in (dict(nx=12,nz=24,dT=.1),dict(nx=18,nz=36,dT=.05,Tm=350.)):
        w2,s,t=rate(.6,.25,2.,**kw); print(kw,"omega^2 %.4f  rate*rho: stop only %.4f, stop and jump %.4f"%(w2,s,t),flush=True)
