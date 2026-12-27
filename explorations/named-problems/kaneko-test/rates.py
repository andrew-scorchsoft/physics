"""Theorem B rates for Kaneko's kernels, per nonlocality length l_k. Two routes to R=a G_reg: cut integral, and k=0 time stepping."""
import numpy as np; from kernels import *; from green import green,trap,volterra,k1; from gnum import wind,cutbasis; from scipy.optimize import brentq
Z0=-25.384+3.795j; EPS=(.3,.1,.05,.03,.01,.003)
if __name__=="__main__":
    ys=np.linspace(.05,60,20000)
    for k in A:
        b,a=ba(k); print("==",k,"zeros off 0 of g (winding on cut):",round(wind(a+b@cutbasis(len(b)-1,ys)),2))
        z=Z0 if k=="BD" else None; tau=np.linspace(.0025,40,16000); G=green(tau,b,a,z); I=trap(tau*G*G,tau)
        t,psi=volterra(b,a,12,.01)
        print("  int d3x G, formula vs stepping:",[(T,round(float(trap(np.r_[(4*np.pi*tau*np.sqrt(np.maximum(T*T-tau**2,0))*G)[tau<T],0],np.r_[tau[tau<T],T])),4),round(float(psi[round(T/.01)]),4)) for T in (1,3,6,11)])
        if k!="BD": print("  int tau (aG)^2 = %.5f, asymptotic rate = %.4f sqrt(eps)"%(a*a*I,abs(a)*np.sqrt(np.pi*I)))
        for e in EPS:
            f=lambda s:e*a*a*4*np.pi/s*trap(tau**2*G*G*k1(s*tau),tau)-1; lo=.7513 if k=="BD" else 1e-3
            r=brentq(f,lo,30)/2 if f(lo)>0 else np.nan
            print("  eps %-6g volume-only exact root %.4f   sqrt law %s"%(e,r,"%.4f"%(abs(a)*np.sqrt(np.pi*I*e)) if k!="BD" else "n/a (mean grows at 0.376)"))
