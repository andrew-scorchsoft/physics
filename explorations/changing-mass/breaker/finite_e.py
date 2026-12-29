"""Second look at order4d.py: the same expectation at finite e, not expanded, centred difference. Shows how fast it becomes linear."""
import numpy as np
from order4d import ball,lag,B
import sys
def F(b,es,batches=30,n=1_000_000):
    m=np.array([b,0,0.]); out=[]
    for _ in range(batches):
        a,ra=ball(n); q,rb=ball(n); a*=1.12; q*=1.12; ra=ra*1.12; rb=rb*1.12
        D=np.linalg.norm(a-q,axis=1); ma=np.linalg.norm(a-m,axis=1); mb=np.linalg.norm(q-m,axis=1); La,Lb,L=lag(ma,b,ra),lag(mb,b,rb),lag(ma,mb,D); row=[]
        for e in es:
            v=[]
            for s in (e,-e):
                Ta=np.maximum(1-ra-2*s*La,0); Tb=np.maximum(1-rb-2*s*Lb,0); x=Ta+Tb-D-2*s*L; p=lambda y: np.maximum(y,0)**2/2
                g=(p(x)-p(x-2*Ta)-p(x-2*Tb))*(Ta>0)*(Tb>0); wa,wb=1+2*s/ma,1+2*s/mb
                v.append(2*(wa*wb*g).mean()/((wa*2*Ta).mean()*(wb*2*Tb).mean()))
            row.append((v[0]-v[1])/(2*e))
        out.append(row)
    o=np.array(out); return o.mean(0),o.std(0,ddof=1)/batches**.5
es=(.03,.01,.003,.001,.0001)
for b in (.2,.3,1.3):
    c,d=F(b,es); print(f"b={b}: "+"  ".join(f"e={e}: {x:+.4f}({y:.4f})" for e,x,y in zip(es,c,d)),flush=True)
