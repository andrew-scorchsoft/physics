"""Try a channel which erases both ends of any occupied edge. Tiny exact graph ensemble."""
import itertools
import numpy as np

def ensemble(m,alpha):
    edges=list(itertools.combinations(range(m),2))
    w=np.array([min(j-i,m+i-j)**(-alpha) for i,j in edges])
    p=-np.expm1(-w)
    d=2**m
    adj=np.zeros((d,d))
    size=0.
    for mask in range(2**len(edges)):
        active=np.array([bool(mask&(1<<j)) for j in range(len(edges))])
        prob=np.prod(np.where(active,p,1-p))
        e=[(1<<i)+(1<<j) for i,j in itertools.compress(edges,active)]
        lost=np.zeros(d,dtype=int)
        for b in e: lost[(np.arange(d)&b)==b]|=b
        dest=lost^np.arange(d)
        assert len(set(zip(dest,lost)))==d
        size+=prob*len(set(dest))
        adj+=prob*((dest[:,None]^dest)==1)*(lost[:,None]==lost)
    direct=sum(np.exp(-sum(v for (i,j),v in zip(edges,w) if (x>>i)&(x>>j)&1)) for x in range(d))
    assert abs(size-direct)<1e-10
    flips=[np.linalg.norm(adj-adj[np.ix_(np.arange(d)^(1<<k),np.arange(d)^(1<<k))],2) for k in range(1,m)]
    print(m,alpha,'isolated',adj[0,1],'crowded',adj[-1,-2],'mean dimension',round(size,6),'flip effects',np.round(flips,5))

if __name__=='__main__':
    for m in [4,5,6]:
        for a in [.5,1.,2.]:
            ensemble(m,a)
