import numpy as np, t3, pickle
from t3 import *
o=t3.run(1.,t3.seeds[1.],.65,amaxt=float(sys.argv[2])); u=o[-1][5]; af=float(sys.argv[2])
u,ok=P.newton(u,af,4.); print(ok)
q2=4.; T=P.tangent(u,af,q2,'q2'); 
if T[1]>0: T=(-T[0],-T[1])
ds=.05; 
for k in range(120):
    u1,_,q21,ok=P.arcstep(u,af,q2,T,ds,'q2')
    if not ok:
        ds/=2
        if ds<1e-4: print('stop'); break
        continue
    u,q2=u1,q21; T=P.tangent(u,af,q2,'q2',ref=T); ds=min(ds*1.2,.4); d=P.diag(u)
    if k%4==0: print('q/qW=%.5f phi=%.4f K=%.5g Kloc w=%.3f F2=%.4g xi2=%.1e gtt=%.4g'%(np.sqrt(q2)/2,np.abs(u[...,6]).max(),d[...,1].max(),P.w[d[0,:,1].argmax()],-d[...,2].min(),d[...,0].max(),u[0,-1,0]),flush=True)
