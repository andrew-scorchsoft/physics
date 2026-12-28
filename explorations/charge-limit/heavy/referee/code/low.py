from three2 import *
D=1.5+np.sqrt(102.25); u=np.array([.352372,11.479126,.357894]); xp=20*.57/D
for Q in (.566,.562,.56,.559,.558,.5577,.5576,.5575):
    w,t=cont(D,xp,u,D,20*Q/D,.05,seq=(10,11,12,13,14,15))
    if w is None: print('stop',Q,t); break
    u=w; xp=20*Q/D; r=u[2]; print('q=%.4f r=%.5f f0=%.5f M=%.4f nu2=%.4f'%(Q,r,u[0],10*(r+2*r**3),nu2(D,20*Q,r)),flush=True)
