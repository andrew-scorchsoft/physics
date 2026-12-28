"""Cold smooth detector: f = Gaussian(width sig) * exp(-+ iEt), centred, at rest. Per-point weight f* W f / sum|f|^2, SJ state.
'emit' = the side where the ordinary vacuum answers, 'click' = the side where it stays silent (up to a Gaussian tail).
Usage: detect.py D(4 link | 2 chain, massless) N reps seed sig links.so"""
import sys,ctypes,numpy as np
from scipy.integrate import quad
from scipy.special import j1
from webs import *
D,N,reps,seed=map(int,sys.argv[1:5]); sig=float(sys.argv[5]); sys.argv=['big',str(D),str(N),str(reps),str(seed),sys.argv[6]]
src=open('big.py').read().split('K=2.5; res=[]')[0]; exec(src)
Es=(.75,1.,1.5,2.,3.)
g=lambda M:4*pi**2*A4*quad(lambda t:t**3*np.exp(-pi*t**4/24)*j1(M*t)/(M*t),1e-9,6,limit=400)[0]   # wrong-sign weight of the averaged link rule
def vac(E,sg):                                       # ordinary vacuum per point; sg=+1 emit, -1 click; norm sum f^2=(4 pi sig^2)^(-D/2) for unit-area f
    F=lambda k:np.exp(-sig**2*(k*k+(k-sg*E)**2))
    if D==4: return quad(lambda k:k/(4*pi**2)*F(k),0,20,limit=400)[0]*(4*pi*sig**2)**2
    return 2*quad(lambda k:F(k)/(4*pi*k),1/sig/20,20,limit=400)[0]*(4*pi*sig**2)       # D=2: infrared cut-off, only indicative
rows=[]
for r in range(reps):
    p,T=sprinkle(D,N,rng)
    if D==4: Del=links(p)
    else:
        C,s=order(p); del s; Del=.5*(C-C.T); del C
    row=[]
    for c in rng.uniform(-.5,.5,(4,D)):
        q=p-c; h=np.exp(-(q**2).sum(1)/(2*sig**2)); h/=np.linalg.norm(h)
        F=np.column_stack([h*u(E*q[:,0]) for E in Es for u in (np.cos,np.sin)]); a_=half_abs(Del,F,50)
        x=[]
        for i,E in enumerate(Es):
            S=a_[2*i]+a_[2*i+1]; X=F[:,2*i]@(Del@F[:,2*i+1]); x+=[S-X,S+X]
        w=np.zeros((N,1)); w[np.argsort((q**2).sum(1))[rng.integers(0,40)],0]=1; row.append(x+[half_abs(Del,w,50)[0]])
    rows.append(np.mean(row,0))
a=np.mean(rows,0); e=np.std(rows,0)/max(1,reps-1)**.5; w=a[-1]
print(f"D={D} N={N} T={T:.1f} width={sig} webs={reps} w={w:.3f}")
for i,E in enumerate(Es):
    print(f"   E={E}: side A {a[2*i]:.3f}+-{e[2*i]:.3f}  side B {a[2*i+1]:.3f}+-{e[2*i+1]:.3f} | ordinary vacuum: emit {vac(E,1):.3f} click {vac(E,-1):.1e}"+(f" | white noise + wrong-sign part: {w+g(E):.3f}" if D==4 else ""),flush=True)
