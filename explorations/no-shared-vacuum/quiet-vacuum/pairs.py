"""Check of step 3 in PROOF.md: given a link of time length t, the chance that a second pair with ends within about sig is also linked falls as 1/t.
f: chance from exp(-V) alone. g: what is left of the correlation after centring, from the overlap of the two intervals. g2: the same when both ends move, so no shared point. All times 16 pi^2 sg^4."""
import numpy as np
from math import pi
rng=np.random.default_rng(0); v=pi/24
def f(t,sg,n=400000,both=False):
    # w = (t, r) with s=t^2-r^2 weighted by exp(-v s^2); xi ~ N(0, 2 sg^2)
    s=np.abs(rng.normal(0,1/np.sqrt(2*v),n)); s=np.minimum(s,t*t*.999); r=np.sqrt(t*t-s); xi=rng.normal(0,sg*2**.5,(n,4))
    a=t+xi[:,0]; R2=(r+xi[:,1])**2+xi[:,2]**2+xi[:,3]**2; s2=a*a-R2; k=(a>0)&(s2>0); e=np.where(k,np.exp(-v*s2**2),0)
    # joint chance of both links from the same x, by intervals' union: Monte Carlo with 200 points in the first interval
    return 16*pi**2*sg**4*e.mean()
def g(t,sg,n=60000,m=150,far=False):
    # centred: E[exp(-|V u V'|) - exp(-V-V')]/E exp(-V) using overlap volume by sampling interval 1 in its rest frame
    out=[]
    for _ in range(n):
        s=min(abs(rng.normal(0,1/np.sqrt(2*v))),t*t*.99); r=np.sqrt(t*t-s); w=np.array([t,r,0,0]); xi=rng.normal(0,sg*2**.5,4); xo=rng.normal(0,sg*2**.5,4)*far; y=w+xi; d2=y-xo; s2=d2[0]**2-(d2[1:]**2).sum()
        if s2<=0 or d2[0]<=0: out.append(0.); continue
        V1=v*s*s; V2=v*s2*s2; 
        if V2>30: out.append(0.); continue
        tau=np.sqrt(s); q=rng.uniform(-.5,.5,(8*m,4)); q=q[np.linalg.norm(q[:,1:],axis=1)<.5-abs(q[:,0])]*tau; q[:,0]+=tau/2; ga=t/tau; be=r/tau
        z=np.c_[ga*q[:,0]+be*q[:,1],be*q[:,0]+ga*q[:,1],q[:,2:]]; d=y-z; c=z-xo; inn=(d[:,0]>0)&(d[:,0]**2>(d[:,1:]**2).sum(1))&(c[:,0]>0)&(c[:,0]**2>(c[:,1:]**2).sum(1)); O=V1*inn.mean() if len(inn) else 0
        out.append(np.exp(-V2)*(np.exp(O)-1))
    return (16*pi**2*sg**4)**(1+far)*np.mean(out)
for sg in (.6,1.,1.5):
    for t in (3,6,12,24,48,96,192): print(sg,t,"mean-type t*f=%.2f f=%.3f"%(t*f(t,sg),f(t,sg)),"centred t*g=%.2f"%(t*g(t,sg)),"both ends moved, centred: t*g2=%.1f"%(t*g(t,sg,n=200000,far=True)),flush=True)
