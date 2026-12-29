"""Does a half-line restriction ever have a faster cone than H?
Models: (i) pi-flux rhombus chain (caged, v=0; cutting a cage frees an edge state);
(ii) long range-2 hopping with asymmetric group velocities; (iii) disorder;
(iv) 'engineered': fast wire with a strong barrier at the cut site (barrier removed by the restriction)."""
import numpy as np
from common import *
rng=np.random.default_rng(2)
def rhombus(n):
    N=3*n; h=np.zeros((N,N))
    for i in range(n):
        a,b,c=3*i,3*i+1,3*i+2
        h[a,b]=h[a,c]=.5
        if i+1<n: h[b,3*i+3]=.5; h[c,3*i+3]=-.5
    return h+h.T
def reach(h,x0,ts,eps):
    w,V=np.linalg.eigh(h); out=[]
    for t in ts:
        psi=(V*np.exp(-1j*w*t))@V[x0].conj(); i=np.nonzero(abs(psi)>eps)[0]; out.append(i.max()-x0)
    return out
ts=[10,20,40,80,120]
N=300
def lr2(N,a=.5,b=.3):
    h=np.zeros((N,N),complex); 
    for i in range(N-1): h[i,i+1]=a
    for i in range(N-2): h[i,i+2]=1j*b
    return h+h.conj().T
barrier=hop(N).copy(); barrier[99,99]=50.
models={"hop":hop(N),"rhombus":rhombus(100),"range2 chiral":lr2(N),"disorder W=2":hop(N)+np.diag(rng.uniform(-1,1,N)),"barrier at 99":barrier}
for nm,h in models.items():
    for cut in (100,101,102):
        full=reach(h,cut,ts,1e-6); res=reach(h[cut:,cut:],0,ts,1e-6)
        print("%-15s cut %d reach full %s restricted %s"%(nm,cut,full,res))
k=np.linspace(-np.pi,np.pi,200001)
# E(k)=2a cos k - 2 b sin 2k  (or sign) ; velocities
g=-2*.5*np.sin(k)-4*.3*np.cos(2*k); print("chiral group velocity range",g.min(),g.max())
print("chiral chain: allowed tilt depends on sign. tail of advance at 60,120,180 sites")
c=Chain(lr2(240),6)
for sg in (1,-1):
    for d in (.4,.5,.6,.7,.8,.9,1.0):
        t=c.tails(c.advance(sg*d*6*np.arange(c.M),2),2); print(sg,d,["%.0e"%t[q//6] for q in (60,120,180)],flush=True)
print("rhombus v=0: big tilts")
c=Chain(rhombus(60),3)
c2=Chain(rhombus(60),4)
for d in (1,3,10):
    for cc in (c,c2):
        t=cc.tails(cc.advance(d*cc.ell*np.arange(cc.M),2),2); print(d,cc.ell,["%.0e"%x for x in t[:8]])
