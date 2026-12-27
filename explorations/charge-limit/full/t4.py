import numpy as np, t3
from t3 import *
o=t3.run(1.,t3.seeds[1.],.65,amaxt=2.)
print(nw)
for r in o[::3]+[o[-1]]: print('  a=%.4f phi=%.4f K=%.5g F2=%.4g xi2=%.1e gttaxis=%.4g'%(r[:5]+(r[5][0,-1,0],)))
for at in [1.,1.5,2.]:
    u=min(o,key=lambda r:abs(r[0]-at))[5]; u,ok=P.newton(u,at,4.,verb=False); d=P.diag(u)
    print('FIXED a',at,ok,'phi %.6f phiax %.6f K %.4f xi2 %.1e gtt %.6f'%(np.abs(u[...,6]).max(),u[0,-1,6],d[...,1].max(),d[...,0].max(),u[0,-1,0]))
c=np.linalg.lstsq(np.polynomial.chebyshev.chebvander(2*P.w-1,nw-1),u[0],rcond=None)[0]
print(np.abs(c[::max(1,nw//10)]))
if nw>=60: print(np.c_[P.w,u[0],d[0,:,1]][::4])
