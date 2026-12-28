from pauli import *
rng=np.random.default_rng(2)
def blockdata(n):
    states=[]
    for sp in lagrangians(n): states+=eigenstates(sp,n)
    Ps=[pmat(v,n) for v in range(1,4**n)]
    X=np.array([[np.real(s.conj()@P@s) for P in Ps] for s in states])  # states x paulis
    return X
D={n:blockdata(n) for n in [1,2,3]}
for (n1,n2) in [(1,1),(1,2),(2,2),(2,3)]:
    X1,X2=D[n1],D[n2]; d1,d2=2**n1,2**n2
    worst=0
    for t in range(60):
        b=rng.normal(size=(X1.shape[1],X2.shape[1]))
        if t%3==1: b=np.outer(rng.normal(size=X1.shape[1]),rng.normal(size=X2.shape[1]))
        if t%3==2: b=b*(rng.random(b.shape)<0.05)
        Y=X1@b@X2.T   # all pairs of states
        lhs=np.mean(Y**4)
        c1=14/d1**2; c2=14/d2**2
        S=np.sum(b**2)
        rhs=c1*c2*S**2 + (1/d1)*c2*np.sum(np.sum(b**2,axis=1)**2) + c1*(1/d2)*np.sum(np.sum(b**2,axis=0)**2) + (1/(d1*d2))*np.sum(b**4)
        worst=max(worst,lhs/rhs)
    print((n1,n2),"max ratio",worst)
