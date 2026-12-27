import numpy as np
from sol import *
P=Prob(nw=20,ns=1); u=P.vac()
R,J=P.pt(u,1.); print('vac resid',np.abs(R).max())
for a in [.1,.3,.5,.6,.65,.67,.675,.677,.678]:
    u,ok=P.newton(u,a,0.,hair=False); d=P.diag(u); print(a,ok,'xi2',d[...,0].max(),'K',d[...,1].max(),'F2',d[0,-1,2],'Q1-Q2',np.abs(u[0,:,0]-u[0,:,1]).max(), u[0,-1])
