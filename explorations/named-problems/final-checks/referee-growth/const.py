from ghat import *
import numpy as np, time
from mpmath import mpf, mp
def run(name,beta,a,N,dps,Tmax):
    b=[-mpf(x)/mpf(a) for x in beta]
    # the first moment must vanish so that G~ is massless: check from f-tilde at small p is done through G_reg below
    R=series(b,N,dps)
    ts=np.linspace(0,Tmax,int(Tmax*40)+1); r=[ev(R,t) for t in ts]
    y=np.array([float(t*x*x) for t,x in zip(ts,r)])
    from scipy.integrate import simpson
    cum=[simpson(y[:k+1],x=ts[:k+1]) for k in range(0,len(ts),40)]
    print(name,"b_k =",[float(x) for x in b])
    for k in range(0,len(ts),20): print("  tau %.2f rhat %+.6e tau^6*rhat %+.4g"%(ts[k],float(r[k]),float(r[k])*ts[k]**6))
    I=simpson(y,x=ts)
    print("  int tau rhat^2 to 1..:",["%.6f"%c for c in cum])
    print("  I = %.6f  0.5*sqrt(4 pi I) = %.5f"%(I,0.5*np.sqrt(4*np.pi*I)),flush=True)
    # normalisation of a G_reg: 2 pi int tau^... : int G_reg tau dtau = 1/(4 pi) if box normalised
    n=np.array([float(t*x) for t,x in zip(ts,r)]); J=simpson(n,x=ts)
    print("  int tau rhat dtau / a * 4 pi = %.5f (1 if continuum normalised, a=%s)"%(J/float(a)*4*np.pi,float(a)))
    return ts,r
if __name__=="__main__":
    Q=mpf
    t=time.time()
    run("L4 minimal",[Q(1),Q(-9),Q(16),Q(-8)],Q(-1),500,250,5.0); print(time.time()-t)
    mp.dps=50
    run("L5 certify.py",[Q(125)/32,-Q(1505)/32,Q(1255)/8,-Q(1055)/4,Q(230),Q(-80)],-Q(119)/32,900,420,7.0); print(time.time()-t)
