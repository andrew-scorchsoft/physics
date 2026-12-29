"""What web_check.py should see at e=0.02, b=0.2: E f at +e, minus 0.1, not expanded, with the same cap on the density."""
import numpy as np
from order4d import ball,lag
m=np.array([.2,0,0.]); e=.02; o=[]
for _ in range(60):
    a,ra=ball(500_000); q,rb=ball(500_000); D=np.linalg.norm(a-q,axis=1); ma=np.linalg.norm(a-m,axis=1); mb=np.linalg.norm(q-m,axis=1); p=lambda y: np.maximum(y,0)**2/2; r=[]
    for s in (0.,e):
        Ta=np.maximum(1-ra-2*s*lag(ma,.2,ra),0); Tb=np.maximum(1-rb-2*s*lag(mb,.2,rb),0); x=Ta+Tb-D-2*s*lag(ma,mb,D)
        g=(p(x)-p(x-2*Ta)-p(x-2*Tb))*(Ta>0)*(Tb>0); wa,wb=np.minimum(1+2*s/ma,1.5),np.minimum(1+2*s/mb,1.5)
        r.append(2*(wa*wb*g).mean()/((wa*2*Ta).mean()*(wb*2*Tb).mean()))
    o.append(r[1]-r[0])
print(f"predicted shift at e=0.02: {np.mean(o):+.5f} +- {np.std(o)/60**.5:.5f}  (straight line from order4d: {-0.0689*e:+.5f})")
