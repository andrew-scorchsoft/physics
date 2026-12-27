import numpy as np, t3
from t3 import *
import shoot as sh
def axis(u,k):  # extrapolate to w=1 by polynomial
    X=P.w; c=np.polynomial.chebyshev.chebfit(2*X-1,u[0,:,k],nw-1); return np.polynomial.chebyshev.chebval(1.,c)
o=t3.run(1.,t3.seeds[1.],.65,amaxt=1.0)
u,ok=P.newton(o[-1][5],1.,4.)
for qq in [1.,.95,.92,.9,.88]:
    u,ok=P.newton(u,1.,(2*qq)**2); d=P.diag(u)
    Q=[axis(u,k) for k in range(7)]
    N0=np.sqrt(Q[0]);M0=np.sqrt(Q[1]);h0=Q[5]/N0;f0=Q[6]
    x,g,r=sh.solve(2*qq,2.,f0,[M0,h0],True)
    K=[sh.invariants(t,r[3].sol(t),2*qq,2.)['K'] for t in np.linspace(sh.R0*2,4,200)]
    print(qq,ok,'DeTurck axis M0,h0,f0',M0,h0,f0,'xi2 %.1e K %.5g'%(d[...,0].max(),d[...,1].max()),'| shoot',x,g,'a=',r[2],'Kaxis',K[0],max(K))
