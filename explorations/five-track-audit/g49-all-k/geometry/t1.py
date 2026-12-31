import numpy as np,sys
from geom import *
s=Sp(2)
for r in (0.7,2.,5.):
    y=point(s,[(r/2,0),(-r/2,0)]);R,L,H,b,Li=s.curv(y)
    ric=np.einsum('ijjl->il',R)
    print(r,'mu err',np.linalg.norm(s.mu(y)[0]-np.eye(2)),'Ric',abs(ric).max(),'Bianchi',abs(R+R.transpose(1,2,0,3)+R.transpose(2,0,1,3)).max(),'pair',abs(R-R.transpose(2,3,0,1)).max(),'|R|^2',(R**2).sum(),'Leig',np.linalg.eigvalsh(L).min())
