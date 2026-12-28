"""Tests Theorem 5 of THEOREM.md on 300 random histories: imperfect records, each in its own fragment, disturbed later. A few seconds."""
import numpy as np
rng=np.random.default_rng(3)
def ru(d,s):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d));H=(A+A.conj().T)/2;w,v=np.linalg.eigh(H);return (v*np.exp(-1j*s*w))@v.conj().T
def app(p,G,q):
    k=len(q);p=np.moveaxis(p,q,range(k));s=p.shape;return np.moveaxis((G@p.reshape(np.prod(s[:k]),-1)).reshape(s),range(k),q)
worst=0;wr=0
for t in range(300):
    m=rng.integers(2,4);L=rng.integers(1,5);dS=m*2;d=m
    psi=ru(dS,3)[:,0].reshape((dS,)+(1,)*0)
    act=psi.reshape(dS);ide=act.copy();mon=act.copy();bound=0;W=0
    act=act.reshape([dS]);ide=ide.reshape([dS]);mon=mon.reshape([dS])
    Pi=[np.kron(np.diag(np.eye(m)[i]),np.eye(2)) for i in range(m)]
    for k in range(L):
        U=ru(dS,2);act,ide,mon=[app(x,U,[0]) for x in(act,ide,mon)]
        X=np.eye(m)+10**rng.uniform(-3,-.8)*(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)));X/=np.linalg.norm(X,axis=0)
        G=X.conj().T@X;B=abs(G-np.eye(m)).max();bound+=(m-1)*B
        u,s,v=np.linalg.svd(X);O=u@v          # polar unitary: ideal record basis
        act=sum(np.multiply.outer(app(act,P,[0]),X[:,i]) for i,P in enumerate(Pi))
        ide=sum(np.multiply.outer(app(ide,P,[0]),O[:,i]) for i,P in enumerate(Pi))
        mon=sum(np.multiply.outer(app(mon,P,[0]),O[:,i]) for i,P in enumerate(Pi))
        # rotate this fragment so ideal basis is computational
        act,ide,mon=[app(x,O.conj().T,[k+1]) for x in(act,ide,mon)]
        j=rng.integers(0,k+1);g=ru(dS*m,10**rng.uniform(-3,-.7))   # disturb one written record, coupled to the system
        act,ide=[app(x,g,[0,j+1]) for x in(act,ide)]
        # monitored branches: keep unchanged part of record j = block diagonal part of g
        gb=g.reshape(dS,m,dS,m).copy()
        for a in range(m):
            for b in range(m):
                if a!=b: gb[:,a,:,b]=0
        mon=app(mon,gb.reshape(dS*m,dS*m),[0,j+1]);W+=m-1
    Q=1-(abs(mon)**2).sum()
    a,i_,c=[x.reshape(dS,-1) for x in(act,ide,mon)]
    # final distance after reading all records: actual unwatched vs ideal unchanged part, plus Q/2 for the rest
    D=sum(abs(np.linalg.eigvalsh(np.outer(a[:,y],a[:,y].conj())-np.outer(c[:,y],c[:,y].conj()))).sum() for y in range(a.shape[1]))/2-Q/2
    worst=max(worst,D/(bound+np.sqrt(W*Q)));wr=max(wr,np.linalg.norm(a-i_)/bound)
print("max (D-Q/2)/(sum(m-1)B+sqrt(WQ)) at most",worst,"; max write error/bound",wr)
