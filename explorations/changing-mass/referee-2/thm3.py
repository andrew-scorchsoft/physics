# Theorem 3: label-only rule K_s = 1/2 sum_k (-1/2rho)^k e_k(labels)/k!, step across a light ray (0.25 | 1) and,
# as a control, a step at rest, where the rule should go wrong.
import numpy as np, math, subprocess
from scipy.special import jv, j0
import mpmath as mp
mp.mp.dps=60
rng=np.random.default_rng(3)
def Ks(l,rho):
    n=len(l); e=[mp.mpf(1)]+[mp.mpf(0)]*n   # e[k] scaled by (-1/2rho)^k / k! at the end
    nz=0
    a=int((l==.25).sum()); b=n-a             # e_k from two binomials
    s=mp.mpf(0); c=mp.mpf(-1)/(2*rho); f=mp.mpf(1)
    A=[mp.binomial(a,i)*mp.mpf('.25')**i for i in range(a+1)]; B=[mp.binomial(b,i) for i in range(b+1)]
    for k in range(min(n,140)+1):
        if k: f*=c/k
        s+=f*sum(A[i]*B[k-i] for i in range(max(0,k-b),min(a,k)+1))
    return float(s/2)
for t,nw in ((10,1500),(20,300)):
    x=[];y=[]
    for w in range(nw):
        n=rng.poisson(t*t/2); u=rng.random(n); v=rng.random(n)
        x.append(Ks(np.where(u<.5,.25,1.),1)); y.append(Ks(np.where(v<u,.25,1.),1))
    x=np.array(x);y=np.array(y); X=math.sqrt(.625)*t; kap=(.0625+1)/2/(2*.625)
    ms=.25*sum(kap**j/math.factorial(j)*jv(j,X)**2 for j in range(40))
    print("tau",t,"light-ray step: true %.5f mean %.5f+-%.5f | mean square theory %.5f sim %.5f+-%.5f"%(.5*j0(X),x.mean(),x.std()/nw**.5,ms,(x**2).mean(),(x**2).std()/nw**.5))
    G=float(subprocess.run(['/tmp/claude-0/s/766337036446/scratchpad/referee2/ref2h','A',str(t),'1','0','1','0','0'],capture_output=True,text=True).stdout.split()[8])
    print("        control, step at rest: true %.5f mean %.5f+-%.5f"%(G,y.mean(),y.std()/nw**.5))
