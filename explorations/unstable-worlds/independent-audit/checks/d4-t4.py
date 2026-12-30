import numpy as np
from scipy.linalg import eig,eigh
from collections import Counter
exec(open('t2b.py').read().split('x={')[0])
def branch(p,q):
    c=Counter()
    for a in range(p+1):
        for b in range(q+1): c[(a+b,3*(a-b)-2*(p-q))]+=1
    return c
for p,q in((1,0),(1,1),(3,0),(0,3),(2,2),(4,1),(3,3)):
    b=branch(p,q); print((p,q),'dim',sum(v*(k[0]+1) for k,v in b.items()),'3_0:',b[(2,0)],'1_0:',b[(0,0)])
nu=1.3982
def scan(D,kind):
    s,K,V,iw=mats(nu,.1,D,.05); n=len(s); ins=s>1e-9
    dw=eigh(V[np.ix_(ins,ins)],K[np.ix_(ins,ins)],eigvals_only=True); st=0; ex=None; N=0
    P2=np.geomspace(.01,300,14)
    for sf in (0,-10,-9,10,100,1000):
      for M in np.geomspace(.003,300,14):
        for c in (P2 if kind!='Z' else [1]):
          if kind=='Z': Kt=K.copy(); Vt=V.copy(); Vt[iw,iw]+=sf*3; Kt[iw,iw]-=M
          else:
            Kt=np.zeros((n+1,n+1)); Vt=Kt.copy(); Kt[:n,:n]=K; Vt[:n,:n]=V; Vt[iw,iw]+=sf; Kt[n,n]=-1; Vt[n,n]=M*(1 if kind=='tach' else -1); Vt[iw,n]=Vt[n,iw]=c
          w=eig(Vt,Kt,right=False); N+=1
          if (abs(w.imag)<1e-7*(1+abs(w))).all() and w.real.min()>1e-7: st+=1; ex=ex or (sf,round(M,4),round(c,3),np.sort(w.real)[:3].round(4))
    print(kind,'D',D,'ND',(dw<0).sum(),'lowest Dirichlet',dw[0].round(5),'fully stable',st,'/',N,ex,flush=True)
for D in (2.3,2.6,3.0,5.0): scan(D,'tach')
for D in (2.3,2.6,3.0): scan(D,'Z')
scan(2.3,'pos')
