"""(C.3) bosons at X9=X10=0 versus square completion with printed (C.8). w=(I^dag,J) rows, wbar=(I,J^dag)."""
import numpy as np
from pencil import eta,s
rng=np.random.default_rng(2); k=3
def H(): m=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)); return m+m.conj().T
cm=lambda a,b:a@b-b@a; dg=lambda m:m.conj().T
def run(sIJ,s2,eb,trans):
    out=[]
    for _ in range(3):
        X=[H() for _ in range(8)]; I=rng.normal(size=(k,1))+1j*rng.normal(size=(k,1)); J=rng.normal(size=(1,k))+1j*rng.normal(size=(1,k))
        w=[dg(I),J]; wb=[I,dg(J)]
        S=-.5*sum(np.trace(cm(a,b)@cm(a,b)) for a in X for b in X)
        S+=sum(np.trace(sum(wb[q]@w[q] for q in range(2))@x@x) for x in X[4:])
        for c in range(3):
            t=s[c].T if trans else s[c]
            W=sum(t[p,q]*wb[p]@w[q] for p in range(2) for q in range(2))
            S+=.25*np.trace(W@W)+.5j*sum(eta(c,eb)[m,n]*np.trace(cm(X[m],X[n])@W) for m in range(4) for n in range(4))
        B=[X[2*i]-1j*X[2*i+1] for i in range(4)]; b=[dg(x) for x in B]
        ER=sum(cm(B[i],b[i]) for i in range(4))+I@dg(I)-dg(J)@J
        E1=cm(B[0],B[1])-cm(b[2],b[3])+sIJ*I@J; E2=-cm(B[0],B[2])-s2*cm(b[1],b[3]); E3=cm(B[0],B[3])-cm(b[1],b[2])
        EK=B[2]@I-b[3]@dg(J); EL=B[3]@I+b[2]@dg(J)
        v=[np.trace(ER@ER),*[2*np.trace(dg(e)@e) for e in (E1,E2,E3)],np.trace(dg(EK)@EK)+np.trace(dg(EL)@EL)]
        out.append(np.r_[S,.25*v[0]+.5*(v[1]+v[2]+v[3])+v[4]].real)
    o=np.array(out); return abs(o[:,0]-o[:,1]).max()
for s2 in (1,-1):
  for sij in (1,-1):
    print('E2 sign of [B2dag,B4dag]:','printed' if s2==1 else 'flipped','; IJ',sij,{(('etabar' if eb else 'eta'),('tauT' if tr else 'tau')):round(run(sij,s2,eb,tr),6) for eb in (1,0) for tr in (0,1)})
