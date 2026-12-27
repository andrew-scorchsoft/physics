import pickle, numpy as np, itertools, time
L,sign,pairs=pickle.load(open("b2.pkl","rb")); NL=len(L); k=2
Qs=list(itertools.product(range(NL),repeat=k)); qidx={q:i for i,q in enumerate(Qs)}
As=list(itertools.product(range(4),repeat=k)); QP=list(itertools.product(pairs,repeat=k))
nQ,nA,nP=len(Qs),len(As),len(QP)
# vectorised W
S1=np.zeros((len(pairs),4,4),dtype=np.int8)
for pi,(x,y,P) in enumerate(pairs):
    for a in range(4):
        for b in range(4): S1[pi,a,b]=sign[(x,a,P)]==sign[(y,b,P)]
W=np.einsum('pab,qcd->pqacbd',S1,S1).reshape(nP,nA,nA)
xs=np.array([qidx[(p[0][0],q[0][0]) if False else (pairs[i][0],pairs[j][0])] for i in range(len(pairs)) for j in range(len(pairs))])
ys=np.array([qidx[(pairs[i][1],pairs[j][1])] for i in range(len(pairs)) for j in range(len(pairs))])
rng=np.random.default_rng(int(time.time()))
ar=np.arange(nP)
def br(fa):
    S=np.zeros((nQ,nA)); np.add.at(S,ys,W[ar,fa[xs],:]); fb=S.argmax(1)
    S=np.zeros((nQ,nA)); np.add.at(S,xs,W[ar,:,fb[ys]]); return S.argmax(1),fb
best=0;t=time.time();restarts=0
while time.time()-t<240:
    fa=rng.integers(nA,size=nQ); v=-1
    for it in range(200):
        fa2,fb=br(fa); nv=W[ar,fa2[xs],fb[ys]].mean()
        if nv>v+1e-12: v=nv; fa=fa2
        else:
            # perturb (iterated local search)
            if rng.random()<0.7 and it<199:
                fa=fa.copy(); idx=rng.integers(nQ,size=10); fa[idx]=rng.integers(nA,size=10); continue
            break
    best=max(best,v); restarts+=1
print("restarts",restarts,"best",best,"(8/9)^2=",(8/9)**2)
