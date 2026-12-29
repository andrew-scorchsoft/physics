"""Averages seen by the blurred source and detector, from the averaged equations (all spatial modes).
source J(t)b(r): b(r)=(1-(r/R)^2)^2 normalised, w(t)=(1-(t/s)^2)^2 normalised, centred at t=0; detectors centred at t=Td.
usage: blur.py Ml Tmax case tstep : prints Td, true, envelope, frozen, step, fixed."""
import numpy as np, sys
from avg import *
from scipy.special import jv
def bhat(q,R):  # transform of normalised (1-r^2/R^2)^2 on the 3-ball: Gamma(9/2) 2^(7/2) J_{7/2}(x)/x^{7/2}
    from scipy.special import gamma
    x=q*R; return np.where(x<1e-3,1-x*x/18,gamma(4.5)*2**3.5*jv(3.5,np.maximum(x,1e-3))/np.maximum(x,1e-3)**3.5)
def w(t,s): return np.where(np.abs(t)<s,15/16/s*(1-(t/s)**2)**2,0.)
def run(ell,Tmax,case,dt=.05,R=2.,s=1.,a=1.,b=2.,nq=None,qmax=7.,ts=None):
    nq=nq or int(36+5*max(0,Tmax-8))  # 36 nodes were too few at Tmax=20 (caught by comparing with the webs)
    ts=Tmax/2 if ts is None else ts
    f={'const':lambda x:a,'switch':lambda x:a if x<ts else b,'drift':lambda x:a+(b-a)*min(max(x/Tmax,0),1),}[case]
    n=int(round((Tmax+2*s)/dt)); t=-s+np.arange(n+1)*dt; mu=np.array([f(x) for x in t])
    nodes=cheb(a,b,9 if Tmax<13 else 22) if case!='const' else np.array([a])
    if case=='switch': nodes=np.array([a,b])
    K=Kernels(ell,Tmax+2*s,nodes)
    x,wq=gl(nq); q=(x+1)*qmax/2; wq=wq*qmax/2
    Td=np.arange(2*s,Tmax+1e-9,.25); D=np.array([w(t-T,s)*dt for T in Td])
    res=np.zeros((4,len(Td)))
    for qi,wi in zip(q,wq):
        l,Kn=K.modes(t-t[0],qi); J=w(t,s)
        tr=true_wave(t,f,qi,lambda x:float(w(np.array(x),s)),sub=2)
        fr,st,fx=march(t,mu,l,Kn,nodes,J)
        if case=='switch':  # trapezoid rule at the jump: average the two one-sided labels of the grid point on it
            j=int(np.argmin(abs(t-ts)))
            if abs(t[j]-ts)<1e-9:
                m2=mu.copy(); m2[j]=a; g=march(t,m2,l,Kn,nodes,J); fr,st,fx=(fr+g[0])/2,(st+g[1])/2,(fx+g[2])/2
        B=wi*qi*qi/(2*np.pi**2)*bhat(qi,R)**2
        for k,z in enumerate((tr,fr,st,fx)): res[k]+=B*(D@z)
    return Td,res
def envelope(Td,g,m):
    """sqrt2 * rms over one period 2 pi/m centred on Td (window clipped at the ends)"""
    return np.array([np.sqrt(2*np.mean(g[np.abs(Td-T)<=np.pi/m]**2)) for T in Td])
if __name__=="__main__":
    ell=float(sys.argv[1]);Tm=float(sys.argv[2]);case=sys.argv[3]
    dt=float(sys.argv[4]) if len(sys.argv)>4 else .05
    ts=float(sys.argv[5]) if len(sys.argv)>5 else None
    # solve a little past Tmax so that the envelope window is full
    Td,r=run(ell,Tm,case,dt,ts=ts)
    env=envelope(Td,r[0],1.2)
    print("# Td true envelope frozen step fixedref   (Ml=%g Tmax=%g %s)"%(ell,Tm,case))
    for i,T in enumerate(Td): print("%6.2f %+.6f %.6f %+.6f %+.6f %+.6f"%(T,r[0,i],env[i],*r[1:,i]))
