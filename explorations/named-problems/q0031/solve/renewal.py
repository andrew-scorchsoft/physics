"""Exact mean square for the density-noise model (weights eps F(eps V), D=4), as a function of tau, no asymptotics:
R=G^2+eps a^2 G^2*R (convolution of Lorentz-invariant retarded functions), <phi^2>=eps^2 a^2 R, all in nonlocal units.
Space integral I(t)=4pi int tau sqrt(t^2-tau^2) f(tau) dtau turns * into an ordinary 1D convolution; invert the Abel transform after."""
import numpy as np, sys, glob
from green import *; from analyse import load
def hat(f,h):   # f at midpoints -> I on grid t=j h, exact sqrt weights per cell
    n=len(f); t=np.arange(n+1)*h; e=np.arange(n+1)*h; I=np.zeros(n+1)
    for j in range(1,n+1): c=(t[j]**2-e[:j+1]**2).clip(0)**1.5/3; I[j]=4*np.pi*np.sum(f[:j]*(c[:-1]-c[1:]))
    return I
def unhat(I,h):
    n=len(I)-1; f=np.zeros(n); e=np.arange(n+1)*h
    for j in range(1,n+1): c=((j*h)**2-e[:j+1]**2).clip(0)**1.5/3; w=c[:-1]-c[1:]; f[j-1]=(I[j]/(4*np.pi)-np.sum(f[:j-1]*w[:-1]))/w[-1]
    return f
def meansq(b,a,z,eps,Tn,h=.02):
    tau=(np.arange(int(Tn/h))+.5)*h; g=green(tau,b,a,z); K=eps*a*a*hat(g*g,h); I=np.zeros(len(K)); 
    for j in range(1,len(K)): I[j]=K[j]+h*np.dot(K[1:j],I[j-1:0:-1])
    # f oscillates grid-to-grid under inversion: smooth by pairing
    f=unhat(I,h); f=(f+np.r_[f[1:],f[-1]])/2; return tau,g,np.sqrt(np.maximum(eps*f,0))   # rms phi = sqrt(eps^2 a^2 R)=sqrt(eps*f)
if __name__=="__main__":
    fs=sorted(glob.glob(sys.argv[1])); d=load(fs); T=float(open(fs[0]).readline().split("T")[1].split()[0])
    O={"L3":(data(3,{}),-25.384+3.795j),"L5":(data(5,{4:230,5:-80}),None)}
    for e in (1.,.3,.1,.03,.01):
        for L in ("L3","L5"):
            (b,a),z=O[L]; q=e**.25; tau,g,r=meansq(b,a,z,e,T*q+.1,h=.02 if e<.5 else .025)
            print(L,"eps",e); 
            for t in sorted(d[f"{L}V_{e:g}"]):
                if t%3!=.5 or t>.85*T: continue
                A=np.array(d[f"{L}V_{e:g}"][t]); B=np.array(d[f"{L}n_{e:g}"][t]); m=(tau/q>t-.5)&(tau/q<t+.5); w=tau[m]**3
                se=lambda x:x.std()/max(len(x)-1,1)**.5
                print("  tau %5.1f | mean phi: theory %10.3e, V %10.3e+-%.0e, n %10.3e+-%.0e | rms: theory %.3e, V %.3e+-%.0e, n %.3e+-%.0e"%(t,e*a*np.average(g[m],weights=w),A[:,1].mean(),se(A[:,1]),B[:,1].mean(),se(B[:,1]),np.sqrt(np.average(r[m]**2,weights=w)),np.sqrt((A[:,2]**2).mean()),se(A[:,2]),np.sqrt((B[:,2]**2).mean()),se(B[:,2])))
