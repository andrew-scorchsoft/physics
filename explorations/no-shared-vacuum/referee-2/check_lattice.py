"""Referee check: the link rule on integer Minkowski lattices.
Z^(2,1) has a loxodromic integer Lorentz map, so Theorem 1 applies.  Z^(1,1) has none
and has finitely many links per point, so a finite homogeneous state exists there."""
import numpy as np, itertools
def causal(v): return v[0]>0 and v[0]**2>=sum(a*a for a in v[1:])
def links(d,T):
    V=[v for v in itertools.product(range(1,T+1),*[range(-T,T+1)]*(d-1)) if causal(v)]
    S=set(V)
    return [v for v in V if not any(tuple(a-b for a,b in zip(v,u)) in S for u in V if u[0]<v[0])]
eta=np.diag([1,-1,-1])
r=np.array([1,1,1]); R=np.eye(3,dtype=int)+2*np.outer(r,eta@r)   # reflection in a root of norm -1
B=R@np.diag([1,-1,-1]) # combine with a rotation by pi
B=B@np.diag([1,1,-1]) if max(abs(np.linalg.eigvals(B)))<1.01 else B
print("B=",B.tolist()," preserves form:",(B.T@eta@B==eta).all()," eigenvalues",np.round(np.linalg.eigvals(B),4))
v=np.array([1,0,0]); orb=[]
for _ in range(4): orb.append(v.tolist()); v=B@v
print("orbit of the link (1,0,0):",orb)
def mean(d,n,L):
    P=np.array(list(itertools.product(range(n),repeat=d))); idx={tuple(p):i for i,p in enumerate(P)}
    D=np.zeros((len(P),)*2)
    for i,p in enumerate(P):
        for l in L:
            j=idx.get(tuple(p+l))
            if j is not None: D[i,j]=1; D[j,i]=-1
    return np.abs(np.linalg.eigvalsh(1j*D)).sum()/2/len(P)
for d,sizes in ((2,(4,8,16,32,48)),(3,(3,5,7,9,11,13))):
    L=[np.array(l) for l in links(d,min(max(sizes)-1,12))]
    c=[sum(1 for l in L if l[0]<=T) for T in range(1,13)]
    print("D=%d future links with t<=T, T=1..12:"%d,c)
    for n in sizes: print("  D=%d side %2d points %5d least mean W(x,x) = %.4f"%(d,n,n**d,mean(d,n,L)),flush=True)
