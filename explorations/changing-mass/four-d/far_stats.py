"""True single-point wave for a switch at ts, and the noise of the long runs. Regulated mode sum exp(-(k eps)^2)."""
import numpy as np, sys
O='./runs/'  # where the raw runs go; they aren't kept in the repo
def G(T,ts,a=1.,b=2.,eps=.06):
    k=np.linspace(0,90,900001); wa,wb=np.sqrt(k*k+a),np.sqrt(k*k+b); u=T-ts
    g=np.sin(wa*ts)*np.cos(wb*u)/wa+np.cos(wa*ts)*np.sin(wb*u)/wb
    return np.trapezoid(k*k*g*np.exp(-(k*eps)**2),k)/(2*np.pi**2)
def env(T,ts):  # sqrt2 rms over one late period, moving x with y and the switch fixed
    x=T+np.linspace(-1,1,21)*np.pi/2/np.sqrt(1.5); x=x[(x>ts)&(np.abs(x-2*ts)>.3)]
    return np.sqrt(2*np.mean([G(t,ts)**2 for t in x]))
def rep(fn,tsf,cols=0):
    a=np.loadtxt(O+fn)
    print("##",fn); print(" rho   T   ts webs | true  envelope | mean+-se  noise+-  median|K-mean|  top5% share | noise/env  (K-true)rms/env")
    rho=a[:,0] if cols else np.ones(len(a)); a=a[:,1:] if cols else a
    for r in np.unique(rho):
        for T in np.unique(a[:,0]):
            z=a[(a[:,0]==T)&(rho==r),3]; n=len(z); ts=tsf(T); d=(z-z.mean())**2; s=d.mean()**.5; g,e=G(T,ts),env(T,ts)
            print(f"{r:4g} {T:4g} {ts:4g} {n:4d} | {g:+.6f} {e:.6f} | {z.mean():+.6f}+-{s/n**.5:.6f} {s:.6f}+-{.5/s*d.std()/n**.5:.6f} {np.median(np.abs(z-z.mean())):.6f} {np.sort(d)[-max(1,n//20):].sum()/d.sum():.2f} | {s/e:7.2f} {np.sqrt(np.mean((z-g)**2))/e:7.2f}")
if __name__=="__main__":
    rep('far_r1_f.4.txt',lambda T:.4*T); rep('far_r1_f.6.txt',lambda T:.6*T); rep('far_r1_ts10.txt',lambda T:10.)
    rep('far_T8_f.4.txt',lambda T:.4*T,1); rep('far_T8_f.6.txt',lambda T:.6*T,1)
