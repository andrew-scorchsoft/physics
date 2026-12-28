import numpy as np
from scipy.interpolate import CubicSpline
def load(fn):
    R=[]
    for ln in open(fn):
        t=ln.split()
        if not t or t[0]!='pt' or t[8]!='0': continue
        R.append({t[i]:float(t[i+1]) for i in range(1,len(t)-1,2)})
    return R
R=load('../work/t45.ld'); s=np.array([r['s0'] for r in R]);A=np.array([r['A0'] for r in R]);Om=np.array([r['Om'] for r in R]);Q=np.array([r['QN'] for r in R])
def par(s,A,ys,n=400001):
    c=np.r_[0,np.cumsum(np.hypot(np.diff(s),np.diff(A)))]; t=np.linspace(0,c[-1],n); return [CubicSpline(c,y)(t) for y in ys]
S,O,q,a=par(s,A,[s,Om,Q,A]); i=S.argmax(); print('e.45 max psi0',S[i],'Om',O[i],'QN',q[i],'A0',a[i]); j=O[:i].argmin(); print(' min Om',O[j],'psi0',S[j])
for v in (1.71,1.72,1.73,1.74):
    k=np.where(np.diff(np.sign(S-v)))[0]; print(v,[(round(O[x],5),round(q[x],4)) for x in k])
R=load('t50.ld'); R=[r for r in R if r['Om']<4]; s=np.array([r['s0'] for r in R]);A=np.array([r['A0'] for r in R]);Om=np.array([r['Om'] for r in R]);Q=np.array([r['QN'] for r in R])
S,O,q,a=par(s,A,[s,Om,Q,A]); i=S.argmax(); print('e.5 max psi0',S[i],'Om',O[i],'QN',q[i])
for v in (1.37,1.38,1.39):
    k=np.where(np.diff(np.sign(S-v)))[0]; print(v,[(round(O[x],5),round(q[x],4)) for x in k])
