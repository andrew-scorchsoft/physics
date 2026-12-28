"""Step 1, D=3: sup of (1+|p|)^{1/2} |nu_R-hat| over p, for several R; H = indicator of 0.3<s<2.5 (no smoothness)."""
import numpy as np
from scipy.special import j0
s=np.linspace(.3,2.5,41); ds=s[1]-s[0]
t=np.linspace(1,2,6001)[1:-1]; dt=t[1]-t[0]
chi=np.exp(-1/((t-1)*(2-t)))*np.exp(4)
for R in (3,6,12,50):
    out=[]
    for P in (10,30,100,300,1000):
        best=0;arg=None
        for f in np.concatenate([np.linspace(0,2,41),1+np.array([-1,1])*3/P]):   # f = p0/|p|
            pp=P/np.hypot(1,f)
            tot=0
            for si in s[::4]:
                rho=np.sqrt(t*t-si/R**2)
                tot+=(chi*2*np.cos(f*pp*t)*2*np.pi*j0(rho*pp)).sum()*dt
            val=abs(tot)/len(s[::4])*np.sqrt(1+P)
            if val>best: best,arg=val,f
        out.append(f"{P}:{best:.3f}@{arg:.2f}")
    print("R",R," |p|: sup*sqrt(1+|p|) @ p0/|p| ", *out)
