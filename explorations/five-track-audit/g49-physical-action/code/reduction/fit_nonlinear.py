import numpy as np
from zm import *
from scipy.optimize import least_squares
rng=np.random.default_rng(1); k=2; ix=Idx(k); C=3.0
r=dict(chi=1,a=1,w=1,wb=1)
Bs=[rnd(k,rng,2) for _ in range(2)]
def cof(x): return {'ll':x[0],'tt':x[1],'a':-4*x[1],'m':x[2],'1':2*x[2],'2':-2*x[2]}
def res(z,sx):
    x=z[:8]+1j*z[8:]; c=cof(x); f={str(i+1):x[3+i] for i in range(5)}; R=[]
    for B in Bs:
        L,Q=linear_terms(ix,c,f,r,C,B,sx=sx); R.append((L+Q).ravel())
    R=np.concatenate(R); return np.concatenate([R.real,R.imag])
for sx in (1,-1):
    best=None
    for t in range(6):
        s=least_squares(res,rng.normal(size=16),args=(sx,),method='lm',max_nfev=1500)
        if best is None or s.cost<best.cost: best=s
        if best.cost<1e-18: break
    x=best.x[:8]+1j*best.x[8:]; print('sx',sx,'cost',best.cost); print(x.round(5))
    c=cof(x); print('I1/C',c['ll']*c['tt']/c['a']**2/C,'I2/C',c['ll']*c['m']/c['1']/c['2']/C)
