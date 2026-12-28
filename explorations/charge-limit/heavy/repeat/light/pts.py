from chk import *
from ad import start
import json
# solve at exact charge from the nearest saved solution before the fold: pts.py TAG q1,q2..
tag=sys.argv[1]; H=json.load(open(tag+'.json')); nf=next((i for i,h in enumerate(H) if h['Ta']>0),len(H))
for q in [float(x) for x in sys.argv[2].split(',')]:
    i=min(range(nf),key=lambda i:abs(H[i]['q']-q)); P,u,a,q2=start('sol_%s_%03d.npz'%(tag,i)); z=np.load('sol_%s_%03d.npz'%(tag,i)); P.setref(u); L=LU(); L.its=(0,0); T=(np.zeros(u.size),1.); t=(q*P.Dl)**2; n=max(1,int(abs(t-q2)/.004)+1); ok=True
    for x in np.linspace(q2,t,n+1)[1:]:
        r=arck(P,u,a,x,T,0.,'a',L,itmax=16); ok=r[3]
        if not ok: print(tag,q,'no convergence at',np.sqrt(x)/2); break
        u=r[0]; P.setref(u)
    if ok: r=arck(P,u,a,t,T,0.,'a',L); u=r[0]; f='sol_%s_q%g.npz'%(tag,q); save(f,P,u,a,t,u0=u,a0=t,c7=P.c7,ref=P.ref); chk(f)
