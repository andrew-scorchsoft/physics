"""Does blurring the source and the detector remove the growth? D=2, m=rho=1, same webs for both rules.
Inserted: G=(1/2)C(1+mu C)^-1. Kernel: K=(1/2)L_n(mu). Response A = sum_{y,x} f(y) G(y,x) h(x) / rho^2,
f,h Gaussian blobs of width w in space and min(w,0.4) in time (so a wave of frequency m is not itself blurred away),
centred at (0,0) and (T,0). Exact mean by quadrature of (1/2)J0(m tau)."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import eval_laguerre,j0
rng=np.random.default_rng(5); mu=.5
sig=np.sqrt(2*(np.sqrt(1+1/16)-1))
def blob(t,x,t0,w):
    wt=min(w,.4); return np.exp(-(t-t0)**2/2/wt**2-x*x/2/w**2)/(2*np.pi*w*wt)
def mean(T,w):
    if w==0: return .5*j0(T)
    wt=min(w,.4)*2**.5; ws=w*2**.5
    t=T+np.linspace(-5,5,401)*wt; x=np.linspace(-5,5,2001)*ws
    tt,xx=np.meshgrid(t,x,indexing='ij'); s=tt**2-xx**2
    g=np.where(s>0,.5*j0(np.sqrt(np.clip(s,0,None))),0)*np.exp(-(tt-T)**2/2/wt**2-xx**2/2/ws**2)/(2*np.pi*wt*ws)
    return g.sum()*(t[1]-t[0])*(x[1]-x[0])
def web(T,ws):
    pad=3.5*max(ws)*1.0+1.5; S=T+2*pad; L=S/np.sqrt(2); N=rng.poisson(L*L)
    u=rng.random(N)*L; v=rng.random(N)*L; o=np.argsort(u+v); u=u[o]; v=v[o]
    t=(u+v)/2**.5-pad; x=(u-v)/2**.5
    C=((u[:,None]<u[None])&(v[:,None]<v[None])).astype(np.float32)
    K=np.where(C>0,.5*eval_laguerre(np.rint(C@C).astype(int),mu),0).astype(np.float64)
    out=[]; I=np.eye(N)+mu*C
    for w in ws:
        f=blob(t,x,0,w); h=blob(t,x,T,w)
        y=.5*C@h; y=solve_triangular(I,y,lower=False,unit_diagonal=True)
        out+=[f@y,f@(K@h)]
    return out
ws=(.7,1.5,3.)
print("T  webs  w | mean | inserted: rms, median|.| | kernel: rms, median|.| ")
res={}
for T,n in ((12,300),(24,200),(36,120),(48,70),(60,40)):
    r=np.array([web(T,ws) for _ in range(n)])
    for i,w in enumerate(ws):
        a=abs(r[:,2*i]); b=abs(r[:,2*i+1]); m0=mean(T,w); res[T,w]=(np.sqrt((a**2).mean()),np.median(a))
        d=abs(r[:,2*i]-m0); dk=abs(r[:,2*i+1]-m0)
        print(f"{T:3d} {n:4d} {w:4.1f} | {m0:+.4f} | {np.sqrt((a**2).mean()):8.4f} {np.median(a):8.4f} | {np.sqrt((b**2).mean()):8.4f} {np.median(b):8.4f} | rms noise ins {np.sqrt((d**2).mean()):8.4f} ker {np.sqrt((dk**2).mean()):8.4f}",flush=True)
for w in ws:
    Ts=np.array([24,36,48,60]); y=np.log([res[T,w][0]*T**.5 for T in Ts]); z=np.log([res[T,w][1]*T**.5 for T in Ts])
    print(f"w={w}: rate of rms*sqrt(T) {np.polyfit(Ts,y,1)[0]:.3f}, of median*sqrt(T) {np.polyfit(Ts,z,1)[0]:.3f}; theory rms {sig/2:.3f}")
