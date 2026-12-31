"""(i) S_B (sum of squares) = SWY matrix formula, >=0 ; (ii) decay of the centred k=2 integrand in the separated region."""
import numpy as np
from model import *
rng=np.random.default_rng(2);m=Model(2)
cm=lambda A,B:A@B-B@A
def Sdirect(x):
    a=np.einsum('mc,cij->mij',x[:12].reshape(4,3),m.TA);c=np.einsum('mc,cij->mij',x[12:36].reshape(6,4),m.TC)
    w=(x[36::2]+1j*x[37::2]).reshape(2,2) # [adot,i]
    S=-2*sum(np.trace(cm(p,q)@cm(p,q)) for p in c for q in c)-sum(np.trace(cm(p,q)@cm(p,q)) for p in c for q in a)
    S+=sum(np.linalg.norm(p@w[u])**2 for p in c for u in(0,1))
    W=np.array([-np.einsum('ui,uv,vj->ji',w.conj(),pauli[k].conj(),w) for k in range(3)])
    tw=sum(np.trace(W[k]@W[k]) for k in range(3))/16; ta=-sum(np.trace(cm(p,q)@cm(p,q)) for p in a for q in a)/8
    tx=1j/8*sum(eta[k,p,q]*np.trace(W[k]@cm(a[p],a[q])) for k in range(3) for p in range(4) for q in range(4))
    return S+tw+ta+tx
X=[rng.normal(size=44) for _ in range(500)]
print('max |S_B - direct|/S =',max(abs(m.SB(x)-Sdirect(x))/m.SB(x) for x in X[:50]),'  min S_B over 500 random x =',min(m.SB(x) for x in X))
# Wick direction: a^0 -> i a^0 (undo rotation) makes -Tr[chi,a0]^2 negative
print('separated region: weight(r) = r^2 r^{-18} <Pf_72> with off-diagonals y ~ N(0,1/r)')
base=rng.normal(size=44)*.6; off=[3*i+j for i in range(4) for j in(1,2)]+[12+4*i+j for i in range(6) for j in(2,3)]
Y=rng.normal(size=(4000,44))
prev=None
for r in(8,16,32,64,128):
    v=[]
    for y in Y[:1500]:
        x=base.copy();x[off]=y[off]/r;x[1]=x[2]=0;x[0]=r
        v.append(pf(np.einsum('i,ijk',x,m.M)).real)
    v=np.array(v);wt=r**-16.*v.mean();wa=r**-16.*abs(v).mean()
    print(r,'mean %.3e +- %.1e   mean|.| %.3e'%(wt,r**-16.*v.std()/len(v)**.5,wa),'' if prev is None else ' local power: mean|.| %.2f'%(np.log(wa/prev)/np.log(2)));prev=wa
