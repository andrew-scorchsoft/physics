"""Elementary bound: mean of W(x,x) over S >= tr|i Delta_S| / (2|S|).
Half-graph: 2n points in a plane, x_i before y_j iff i<=j, all relations links."""
import numpy as np
def order(P):   # P: (N,D), time first
    d=P[None]-P[:,None]; return (d[...,0]>0)&(d[...,0]**2>(d[...,1:]**2).sum(-1))
def links(C): 
    c=C.astype(float); return C&((c@c)<.5)
rng=np.random.default_rng(0)
for n in (4,16,64,256):
    i=np.arange(n)
    u=np.r_[i,i+.5]; v=np.r_[-i,10.*n-i]
    for D in (2,3,4):
        P=np.zeros((2*n,D)); P[:,0]=(u+v)/2; P[:,1]=(u-v)/2
        P+=rng.uniform(-1,1,P.shape)*1e-4/n         # strict, so survives a small shake
        C=order(P); L=links(C); T=np.triu(np.ones((n,n),bool))
        assert (C==L).all() and (L[:n,n:]==T).all() and L.sum()==T.sum()
    X=1j*(L.astype(float)-L.T); half=abs(np.linalg.eigvalsh(X)).sum()/(4*n)
    sv=1/(2*np.sin((2*np.arange(1,n+1)-1)*np.pi/(4*n+2)))
    print(f"n={n}: tr|iD|/(2|S|) = {half:.4f}  formula {sv.sum()/(2*n):.4f}  lower bound ln(2n+1)/2pi = {np.log(2*n+1)/2/np.pi:.4f}")
print("Link rule on sprinkled causal diamonds: least possible mean W(x,x) (Sorkin-Johnston reaches it)")
def diamond(N,D):
    out=[]
    while len(out)<N:
        q=rng.uniform(-1,1,(4*N,D)); q=q[abs(q[:,0])+np.linalg.norm(q[:,1:],axis=1)<1]; out+=list(q)
    return np.array(out[:N])
for D in (2,3,4):
    row=[]
    for N in (125,250,500,1000,2000):
        k=max(1,1000//N); m=[]
        for _ in range(k):
            L=links(order(diamond(N,D))).astype(float); m.append(abs(np.linalg.eigvalsh(1j*(L-L.T))).sum()/(2*N))
        row.append(f"{N}: {np.mean(m):.3f}")
    print(f"  D={D}  ",'  '.join(row))
