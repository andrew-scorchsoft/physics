import pickle, numpy as np, itertools, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
L,sign,pairs=pickle.load(open("b2.pkl","rb"))
NL=len(L); k=int(sys.argv[1]); tl=float(sys.argv[2]) if len(sys.argv)>2 else 60
# build k-fold game
Qs=list(itertools.product(range(NL),repeat=k)); qidx={q:i for i,q in enumerate(Qs)}
As=list(itertools.product(range(4),repeat=k))
QP=list(itertools.product(pairs,repeat=k))
nQ,nA,nP=len(Qs),len(As),len(QP)
# compat[p][alpha] -> list of beta
def compat(pp,al,be):
    return all(sign[(x,a,P)]==sign[(y,b,P)] for (x,y,P),a,b in zip(pp,al,be))
W=np.zeros((nP,nA,nA),dtype=np.int8)
for pi,pp in enumerate(QP):
    for ai,al in enumerate(As):
        for bi,be in enumerate(As):
            W[pi,ai,bi]=compat(pp,al,be)
xs=np.array([qidx[tuple(p[0] for p in pp)] for pp in QP]); ys=np.array([qidx[tuple(p[1] for p in pp)] for pp in QP])
# heuristic: alternating best response
rng=np.random.default_rng(0)
def value(fa,fb): return W[np.arange(nP),fa[xs],fb[ys]].mean()
best=0; t0=time.time()
for r in range(int(sys.argv[3]) if len(sys.argv)>3 else 200):
    fa=rng.integers(nA,size=nQ); fb=rng.integers(nA,size=nQ)
    v=-1
    while True:
        # Bob BR
        S=np.zeros((nQ,nA)); np.add.at(S,ys,W[np.arange(nP),fa[xs],:]); fb=S.argmax(1)
        S=np.zeros((nQ,nA)); np.add.at(S,xs,W[np.arange(nP),:,fb[ys]]); fa=S.argmax(1)
        nv=value(fa,fb)
        if nv<=v+1e-12: break
        v=nv
    if v>best: best=v; bfa,bfb=fa.copy(),fb.copy()
print("k",k,"heuristic best",best, "x 2^m", best*2**k, "time",time.time()-t0)
np.save(f"best{k}.npy",np.stack([bfa,bfb]))
if tl>0:
    nv=nQ*nA*2+nP*nA
    c=np.zeros(nv); c[2*nQ*nA:]=-1.0/nP
    rows=[];lb=[];ub=[]
    A=lil_matrix((2*nQ+2*nP*nA,nv)); r=0
    for q in range(nQ):
        for al in range(nA): A[r,q*nA+al]=1
        lb.append(1);ub.append(1);r+=1
    for q in range(nQ):
        for al in range(nA): A[r,nQ*nA+q*nA+al]=1
        lb.append(1);ub.append(1);r+=1
    for pi in range(nP):
        for al in range(nA):
            vi=2*nQ*nA+pi*nA+al
            A[r,vi]=1; A[r,xs[pi]*nA+al]=-1; lb.append(-np.inf); ub.append(0); r+=1
            A[r,vi]=1
            for be in np.nonzero(W[pi,al])[0]: A[r,nQ*nA+ys[pi]*nA+be]=-1
            lb.append(-np.inf); ub.append(0); r+=1
    integ=np.zeros(nv); integ[:2*nQ*nA]=1
    # symmetry breaking: fix Alice's answer on question 0 to 0
    lo=np.zeros(nv); hi=np.ones(nv); lo[0]=1
    res=milp(c,constraints=LinearConstraint(csr_matrix(A),lb,ub),integrality=integ,bounds=Bounds(lo,hi),options={"time_limit":tl,"disp":False})
    print("MILP status",res.status,res.message,"value",-res.fun if res.x is not None else None,"dual bound", getattr(res,'mip_dual_bound',None))
