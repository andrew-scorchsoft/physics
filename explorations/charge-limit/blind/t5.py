from ir import *
from cont import onset,aa
import sys
for nz in (20,28):
    q=1.8;De=2
    s=S2(nz,1,De,q); U=s.dirvals(.1); a0=aa(onset(q,De)); print('a0',a0)
    for b in (.1,.4,.5,.6): U=s.solve(U,min(b,a0-1e-4))[0]
    ap=.16; U[6]=ap*s.Z**2; ii=6*s.M+nz-1; r=s.solve(U,a0,extra=(ii,.15),itmax=40); print(r[1])
    for v in np.arange(.2,.8,.05):
        rn=s.solve(r[0],r[1],extra=(ii,v),itmax=25)
        if rn is None: print('fail',v); break
        r=rn; i=s.info(r[0],r[1]); print('v %.2f a %.5f xi2 %.1e'%(v,r[1],i['xi2']),np.round([ax(s,r[0][f])[0] for f in range(7)],4))
