"""Claim (1): is Omega = +-d beta as forms on the WHOLE space (moduli, log a_D, PCO positions)?
Omega (three-form, all PCO branches incl. matter pairs) is built separately; beta is differentiated numerically."""
from engine import *
import time,sys
seed=int(sys.argv[1]) if len(sys.argv)>1 else 1
import random; R=random.Random(seed); rc=lambda s=1:C(round(s*R.uniform(-1,1),3),round(s*R.uniform(-1,1),3))
base=dict(Z=C('.3','.7'),B=C('.3','-.9'),X=C('1.9','.1'),D=C('-.2'),Y=C('.9','.2'),R=C('-3.1','.4'))
P0={k:v+rc()/10 for k,v in base.items()}; ps0=[C('.5','2.1'),C('-1.7','.6'),C('2.8','-1.3')]
V=[{**{k:rc() for k in P0},'L':rc()} for _ in range(3)]; W=[[rc() for _ in range(3)] for _ in range(3)]
t=time.time(); h,d=Omega(P0,V,ps0,W); print('Omega horizontal',h.str(12),' dp part',d.str(12),'%.0fs'%(time.time()-t),flush=True)
# d beta(e1,e2,e3) for constant directions. moving points with constant velocity; v_D(w)=v+L(w-D) with L const.
hh=A('1e-12')
def B(s,i,j): return beta({k:P0[k]+sum(s[m]*V[m][k] for m in range(3)) for k in P0},[V[i],V[j]],[ps0[q]+sum(s[m]*W[m][q] for m in range(3)) for q in range(3)])
db=A(0)
for k,sg,(i,j) in ((0,1,(1,2)),(1,-1,(0,2)),(2,1,(0,1))):
    e=lambda x:[x if m==k else A(0) for m in range(3)]
    db+=sg*(B(e(hh),i,j)-B(e(-hh),i,j))/(2*hh)
print('d beta',db.str(12),'%.0fs'%(time.time()-t))
for s in (1,-1): print('sign of dp part',s,' ratio Omega/dbeta',((h+s*d)/db).str(12))
best=min(abs(complex((h+s*d)/db)-e) for s in (1,-1) for e in (1,-1)); assert best<1e-9,best
assert abs(complex(d/h))>1e-3
print('PASS Omega = +-d beta including PCO-motion terms')
