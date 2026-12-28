import sys; sys.path.insert(0,'../x')
from ad import *
# step a at fixed charge from a saved solution
f,tag=sys.argv[1:3]; A=[float(t) for t in sys.argv[3].split(',')]
P,u,a,q2=start(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); L=LU(); L.its=(0,0); T=(np.zeros(u.size),1.)
for t in A:
    r=arck(P,u,t,q2,T,0.,'a',L,itmax=15); assert r[3],t; u=r[0]; rep(P,u,t,q2,tag)
    save('sol_%s_a%.2f.npz'%(tag,t),P,u,t,q2,u0=u,a0=t,T0=T[0],T1=T[1],c7=P.c7,ref=P.ref); P.setref(u)
