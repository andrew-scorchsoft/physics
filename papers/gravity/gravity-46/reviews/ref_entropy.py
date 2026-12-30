"""Corollary 3 on real scaling families: three BPS black holes, h fixed and finite, alpha_ij/r_ij = mu + t_ij with mu -> infinity."""
import time; import numpy as np
from ref_common import *
rng=np.random.default_rng(5); t0=time.time(); st=dict(families=0,positive=0,violate_when_positive=0,not_positive=0,violate_when_not_positive=0); m=np.inf
rt=lambda g:np.sqrt(max(np.linalg.det(T(g,g)),0))
while time.time()-t0<50:
    g0=bps(rng); near=10**rng.uniform(-1.5,1); G=[np.exp(rng.normal())*g0*(rng.random()<.7)+near*bps(rng) for _ in range(3)]
    if any(np.linalg.eigvalsh(T(g,g))[0]<=0 for g in G): continue
    K=sum(G); a=np.array([sy(G[0],G[1]),sy(G[1],G[2]),sy(G[2],G[0])])
    if not (np.all(a>0) or np.all(a<0)): continue
    b=np.sort(abs(a)); 
    if b[2]>=.98*(b[0]+b[1]): continue
    h=bps(rng); E=np.array([sy(K,e.reshape(4,2)) for e in np.eye(8)]); h=h-(sy(K,h)*E/(E@E)).reshape(4,2)
    if np.linalg.eigvalsh(T(h,h))[0]<=.01: continue
    # Denef: x12-x31=-th1, x23-x12=-th2, x31-x23=-th3 with xij=alpha_ij/r_ij, th=sy(G_a,h)
    th=[sy(g,h) for g in G]; sgn=np.sign(a[0]); out=[]
    for mu in 10.**np.arange(2,6)*np.abs(th).max()*sgn:
        x12=mu; x31=mu+th[0]; x23=mu-th[1]; r12,r23,r31=a/np.array([x12,x23,x31])
        if min(r12,r23,r31)<=0: break
        cx=(r12**2+r31**2-r23**2)/(2*r12*r31)
        if abs(cx)>=1: break
        X=np.array([[0,0,0],[r12,0,0],[r31*cx,r31*np.sqrt(1-cx*cx),0]]); M,err=Mat(G,h,X)
        w=np.linalg.eigvalsh((M+M.T)/2); out.append(w[0]/np.abs(M).max()*mu*sgn); 
    if len(out)<4: continue
    st['families']+=1; pos=all(o>1e-6 for o in out[:3]); ex=rt(K)-sum(rt(g) for g in G) if np.linalg.eigvalsh(T(K,K))[0]>0 else -1
    st['positive' if pos else 'not_positive']+=1
    if pos: m=min(m,ex/rt(K))
    if ex<0: st['violate_when_positive' if pos else 'violate_when_not_positive']+=1
print(st,"; least (S-sum S_a)/S in positive families %.3g"%m)
