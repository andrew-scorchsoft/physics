from step import *; from scipy.special import ive; from scipy.optimize import brentq as bq
import time
K=int(sys.argv[1]); d=np.load(f'step{K}.npz'); r1=d['r1']; T=32.; out={}
for eps in (.01,.03,.1,.3):
    t0=time.time()
    # kernel on h=.02 and .01 grids, taken from the time-stepped rhat (Method 2 input only)
    rich=d['r'];  # Richardson values on .02 grid
    c1=np.interp(np.arange(3201)*.01,np.arange(1601)*.02,rich-r1[::2]); f1=(r1+c1)**2; f2=f1[::2]
    a=volterra(f2,f2,eps,.02,1600); b=volterra(f1,f1,eps,.01,3200); m=(4*b[::2]-a)/3
    x=np.arange(1601)*.02; out[eps]=m
    def fit(t1,t2):
        i,j=int(round(t1/.02)),int(round(t2/.02)); L=np.log(m[j]*x[j]/(m[i]*x[i]))
        g=lambda s:np.log(ive(1,s*x[j])/ive(1,s*x[i]))+s*(x[j]-x[i])-L
        return bq(g,1e-3,5)
    s1,s2=fit(16,24),fit(24,32)
    dm=np.diff(m); mins=[round(x[i+1],2) for i in range(len(dm)-1) if dm[i]<0<=dm[i+1]]
    gi=np.argmin(m); last=mins[-1] if mins else None
    plain=.5*np.log(m[1600]/m[1200])/8
    print(f'K{K} eps{eps}: rms rate I1-fit [16,24]={s1/2:.6f} [24,32]={s2/2:.6f} plain slope {plain:.4f}; global min tau={x[gi]:.2f} m={m[gi]:.4g}; local mins {mins[:12]}..last {last}; plateau 2pi eps A^2 ; rms(M)at min={eps*m[gi]**.5:.4g} disc diff {abs(a[-1]/b[-1]-1):.1e} t{time.time()-t0:.0f}',flush=True)
np.savez(f'M{K}.npz',x=x,**{str(k):v for k,v in out.items()})
