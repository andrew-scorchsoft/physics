import numpy as np
rng=np.random.default_rng(1)
T={n:np.load(f"T{n}.npy")[:,1:] for n in [1,2,3]}  # drop identity column
def scalar_check(n,trials=2000):
    X=T[n];d=2**n;worst=0
    for t in range(trials):
        kind=t%4
        if kind==0: b=rng.normal(size=X.shape[1])
        elif kind==1: b=np.zeros(X.shape[1]);b[rng.integers(X.shape[1])]=1
        elif kind==2: b=rng.normal(size=X.shape[1])*(rng.random(X.shape[1])<0.2)
        else: b=rng.standard_cauchy(size=X.shape[1])
        if not b.any(): continue
        Y=X@b;lhs=np.mean(Y**4)
        rhs=14*np.sum(b**2)**2/d**2+np.sum(b**4)/d
        worst=max(worst,lhs/rhs)
    return worst
for n in [1,2,3]: print("scalar n=",n,"max lhs/rhs",scalar_check(n))
# local adversarial: maximise ratio by gradient-free hill climbing
def ratio(b,X,d):
    Y=X@b;return np.mean(Y**4)/(14*np.sum(b**2)**2/d**2+np.sum(b**4)/d)
for n in [1,2,3]:
    X=T[n];d=2**n;best=0
    for r in range(20):
        b=rng.normal(size=X.shape[1]);cur=ratio(b,X,d)
        for it in range(3000):
            c=b+0.1*rng.normal(size=b.size)*(rng.random(b.size)<0.1)
            v=ratio(c,X,d)
            if v>cur: b,cur=c,v
        best=max(best,cur)
    print("hill n=",n,best)
# product (two blocks) check of tensorised inequality
def prod_check(n1,n2,trials=300):
    X1=T[n1];X2=T[n2];d1=2**n1;d2=2**n2;worst=0
    for t in range(trials):
        kind=t%3
        B=rng.normal(size=(X1.shape[1],X2.shape[1]))
        if kind==1: B=B*(rng.random(B.shape)<0.05)
        if kind==2: B=np.outer(rng.normal(size=X1.shape[1]),np.eye(X2.shape[1])[0])+0.01*B
        if not B.any(): continue
        Yv=np.einsum('ip,pq,jq->ij',X1,B,X2) # states i (block1) x j (block2)
        lhs=np.mean(Yv**4)
        B2=B**2
        rhs=(14/d1**2)*(14/d2**2)*B2.sum()**2 + (1/d1)*(14/d2**2)*np.sum(B2.sum(1)**2) \
            +(14/d1**2)*(1/d2)*np.sum(B2.sum(0)**2)+(1/d1)*(1/d2)*np.sum(B2**2)
        worst=max(worst,lhs/rhs)
    return worst
for (a,b) in [(1,1),(1,2),(2,2),(2,3)]:
    print("product",a,b,prod_check(a,b))
