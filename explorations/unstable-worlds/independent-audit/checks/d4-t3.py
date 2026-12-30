import numpy as np
from scipy.linalg import eig,eigh
exec(open('t2b.py').read().split('x={')[0])
# ghost counterexample near and away from threshold (nu=1.3982, pi/nu=2.247)
nu=1.3982
for D in (2.3,2.5,3.0,4.0,7.0):
    s,K,V,iw=mats(nu,.1,D,.05); n=len(s); ins=s>1e-9
    dw=eigh(V[np.ix_(ins,ins)],K[np.ix_(ins,ins)],eigvals_only=True); st=0; ex=None; N=0
    for sf in (1,10,30,100,1000):
      for M in np.geomspace(.003,30,14):
        for c in np.geomspace(.01,300,16):
          Kt=np.zeros((n+1,n+1)); Vt=Kt.copy(); Kt[:n,:n]=K; Vt[:n,:n]=V; Vt[iw,iw]+=sf; Kt[n,n]=-1; Vt[n,n]=-M; Vt[iw,n]=Vt[n,iw]=c
          w=eig(Vt,Kt,right=False); N+=1
          if (abs(w.imag)<1e-7*(1+abs(w))).all() and w.real.min()>1e-6: st+=1; ex=ex or (sf,M,c,np.sort(w.real)[:3])
    print('ghost D',D,'ND',(dw<0).sum(),'stable',st,'/',N,ex,flush=True)
# U(2) branching of SU(3) irreps: count of (isospin 1,Y=0) and (0,0)
from collections import Counter
def branch(p,q):
    c=Counter()
    for a in range(p+1):
        for b in range(q+1): c[(a+b, 3*(a-b)-(p-q))]+=1   # 2I=a+b, 3Y=3(a-b)-(p-q)... 
    return c
for p,q in((1,0),(1,1),(3,0),(0,3),(2,2),(4,1),(3,3)):
    b=branch(p,q); dim=sum(v*(k[0]+1) for k,v in b.items()); print((p,q),'dim',dim,'3_0:',b[(2,0)],'1_0:',b[(0,0)])
# sourced 1_0 background: regular interior b*sin(th(rho))/sinh^3-like, exterior Dirichlet cut-off at rho_c; jump J in dphi/drho at wall. large-rho: phi=e^{-2rho} sin
R=71.173
for nu in (.6708,1.3982,1.7889):
  out=[]
  for S in np.linspace(2,4,9):
    # interior: phi=b e^{2(R-r)} sin(nu r-atan nu)/|..|; exterior: a e^{-2(r-R)} sin(nu(S-(r-R)))
    t=nu*R-np.arctan(nu); A=np.array([[np.sin(t),-np.sin(nu*S)],[-( -2*np.sin(t)+nu*np.cos(t)), (-2*np.sin(nu*S)-nu*np.cos(nu*S))]])
    b,a=np.linalg.solve(A,[0,1.]); out.append(round(abs(b),2))
  print('nu',nu,'|b|/J for cut-off S=2..4:',out,'; core amp ~ J*e^{2R}/12*b = 1e-32*%.1e*b'%(np.exp(2*R)*nu*np.sqrt(1+nu**2)/12))
