"""Lead's check of Theorem 5 in THEOREM.md on 300 random histories: imperfect records, each in its own fragment, disturbed later.
Separate code from the referee's kept_review.py. A few seconds. Every number is a calculation."""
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
    act=psi.reshape(dS);ide=act.copy();mon=act.copy();real=act.copy();bound=0;W=0
    act=act.reshape([dS]);ide=ide.reshape([dS]);mon=mon.reshape([dS]);real=real.reshape([dS])
    Pi=[np.kron(np.diag(np.eye(m)[i]),np.eye(2)) for i in range(m)]
    for k in range(L):
        U=ru(dS,2);act,ide,mon,real=[app(x,U,[0]) for x in(act,ide,mon,real)]
        X=np.eye(m)+10**rng.uniform(-3,-.8)*(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)));X/=np.linalg.norm(X,axis=0)
        G=X.conj().T@X;B=abs(G-np.eye(m)).max();bound+=(m-1)*B*B
        u,s,v=np.linalg.svd(X);O=u@v          # polar unitary: ideal record basis
        act=sum(np.multiply.outer(app(act,P,[0]),X[:,i]) for i,P in enumerate(Pi))
        ide=sum(np.multiply.outer(app(ide,P,[0]),O[:,i]) for i,P in enumerate(Pi))
        mon=sum(np.multiply.outer(app(mon,P,[0]),O[:,i]) for i,P in enumerate(Pi))
        real=sum(np.multiply.outer(app(real,P,[0]),X[:,i]) for i,P in enumerate(Pi))
        # rotate this fragment so ideal basis is computational
        act,ide,mon,real=[app(x,O.conj().T,[k+1]) for x in(act,ide,mon,real)]
        j=rng.integers(0,k+1);g=ru(dS*m,10**rng.uniform(-3,-.7))   # disturb one written record, coupled to the system
        act,ide=[app(x,g,[0,j+1]) for x in(act,ide)]
        # monitored branches: keep unchanged part of record j = block diagonal part of g
        gb=g.reshape(dS,m,dS,m).copy()
        for a in range(m):
            for b in range(m):
                if a!=b: gb[:,a,:,b]=0
        mon,real=[app(x,gb.reshape(dS*m,dS*m),[0,j+1]) for x in(mon,real)];W+=m-1
    Qi=1-(abs(mon)**2).sum();Q=1-(abs(real)**2).sum()   # chance of a seen change, ideal and real writing
    a,i_,c=[x.reshape(dS,-1) for x in(act,ide,mon)]
    # upper estimate of the distance from the real unwatched run to the ideal watched one, records read in the polar basis
    D=(sum(abs(np.linalg.eigvalsh(np.outer(a[:,y],a[:,y].conj())-np.outer(c[:,y],c[:,y].conj()))).sum() for y in range(a.shape[1]))+Qi)/2
    worst=max(worst,D/(np.sqrt(bound)+np.sqrt(W*Q)+Q/2));wr=max(wr,np.sqrt(max(0,1-abs(np.vdot(a,i_))**2)/bound))
print("largest distance/bound:",round(worst,3),"; largest writing term/bound:",round(wr,3))
# worst case for many events: L qubits in |+>, each recorded with overlap B, distance from ideal writing sqrt(1-c^(2L)) against sqrt(L)B
for L in(1,10,100,1000):
    B=.01;c2=(1+np.sqrt(1-B*B))/2;print("L =",L,"exact two-outcome distance",round(np.sqrt(1-c2**L),4),"bound",round(np.sqrt(L)*B,4),"first version, linear",round(L*B,4))
