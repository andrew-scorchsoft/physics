from rt import *
import time
D=8.;m2=D*(D-3);q=8*1.02
# map: for each f0 scan b0 for class changes, then find slow-mode sign change
for f0 in (.2,.25,.28,.3,.35,.4):
    bs=np.linspace(6,8.5,26); cl=[]
    for b in bs:
        r=shoot(f0,b,q,m2); cl.append('T' if len(r.t_events[0]) else 'N' if len(r.t_events[1]) else 'B' if len(r.t_events[2]) else 'x')
    print(f0,''.join(cl),flush=True)
