from build import *; import sys
from flint import fmpq_mat, fmpq
name=sys.argv[1]
g=F[fr[name]]; K=ker(g@g-g+I); gF=gram(K); a=restrict(K,g)
d=det(gF); s=fmpz_mat(gF.tolist()).snf(); e=int(s[3,3])
Dq=fmpq_mat(fmpz_mat(gF.tolist())).inv()*e; Dn=np.array([[int(Dq[i,j].p)//int(Dq[i,j].q) for j in range(4)] for i in range(4)])
def red(v): return tuple(int(t)%e for t in v)   # element v/e mod K
els={red(np.zeros(4,int))}; fro=list(els)
while fro:
    n=[]
    for v in fro:
        for r in Dn:
            w=red(np.array(v)+r)
            if w not in els: els.add(w); n.append(w)
    fro=n
assert len(els)==d
q=lambda v:(int(np.array(v)@gF@np.array(v)))%(2*e*e)      # q*e^2 mod 2e^2
act=lambda v:red(np.array(v)@a)
els=sorted(els)
def span(gs):
    S={}
    # words: map element -> coefficients in generators gi, g*gi
    base=[]
    for x in gs: base+= [x,act(x)]
    return base
order=lambda v:next(k for k in range(1,e+1) if not any((k*t)%e for t in v))
# find 2 module generators
def gen(bs):
    S={red(np.zeros(4,int))};f=list(S)
    while f:
        n=[]
        for v in f:
            for b in bs:
                w=red(np.array(v)+b)
                if w not in S:S.add(w);n.append(w)
        f=n
    return S
big=[x for x in els if order(x)==e]
gs=None
for x in big:
    if len(gen(span([x])))==d: gs=[x];break
if gs is None:
  for x in big:
    for y in els:
        if len(gen(span([x,y])))==d: gs=[x,y];break
    if gs:break
print('generators',gs)
ident={}
bs=span(gs)
from itertools import product
co={}
for c in product(range(e),repeat=len(bs)):
    v=red(sum(ci*np.array(b) for ci,b in zip(c,bs))); co.setdefault(v,[]).append(c)
def bil(u,v): return int(np.array(u)@gF@np.array(v))%(e*e)
cand=[[y for y in els if order(y)==order(x) and (q(y)+q(x))%(2*e*e)==0] for x in gs]
sol=None
for im in product(*cand):
    bi=span(im)
    if any((bil(bs[i],bs[j])+bil(bi[i],bi[j]))%(e*e) for i in range(len(bs)) for j in range(i)): continue
    psi={}
    ok=True
    for v,cs in co.items():
        ims={red(sum(ci*np.array(b) for ci,b in zip(c,bi))) for c in cs}
        if len(ims)>1: ok=False;break
        psi[v]=ims.pop()
    if not ok or len(set(psi.values()))<d: continue
    assert all((q(psi[v])+q(v))%(2*e*e)==0 and psi[act(v)]==act(psi[v]) for v in els)
    sol=psi;break
print('anti-isometry commuting with g:',sol is not None)
if sol is None: raise SystemExit
# Build Gamma: Leech = {(c,f)}; Gamma = {(c, psi(f))} with form (c.c) - (f'.f')
# project Leech basis to F: coordinates in basis K times e
gFi=fmpq_mat(fmpz_mat(gF.tolist())).inv()
pr=fmpq_mat(fmpz_mat((G@K.T).tolist()))*gFi*e
pr=np.array([[int(pr[i,j].p)//int(pr[i,j].q) for j in range(4)] for i in range(24)])  # row i: e_i proj *e
# vectors in Q^{24}+Q^4: (x - proj(x) , psi) scaled by e: c = e*x - pr@K
rows=[]
for i in range(24):
    x=np.zeros(24,int);x[i]=e
    c=x-pr[i]@K
    rows.append(np.concatenate([c,np.array(sol[red(pr[i])])]))
for j in range(4):
    v=np.zeros(28,int); v[24+j]=e; rows.append(v)
H=fmpz_mat([list(map(int,r)) for r in rows]).hnf()
B=np.array([[int(H[i,j]) for j in range(28)] for i in range(24)]); assert all(H[i,j]==0 for i in range(24,28) for j in range(28))
Q=np.zeros((28,28),int);Q[:24,:24]=G;Q[24:,24:]=-gF
Gm=B@Q@B.T; assert (Gm%(e*e)==0).all(); Gm//=e*e
print('det',det(Gm),'even',all(Gm[i,i]%2==0 for i in range(24)))
ev=np.linalg.eigvalsh(Gm.astype(float)); print('signature',(ev>0).sum(),(ev<0).sum())
g28=np.zeros((28,28),int);g28[:24,:24]=g;g28[24:,24:]=a
# matrix of g on Gamma: B g28 = R B, R = (B g28 Q B^T) (B Q B^T)^-1
R=fmpq_mat(fmpz_mat((B@g28@Q@B.T).tolist()))*fmpq_mat(fmpz_mat((Gm*e*e).tolist())).inv()
assert all(R[i,j].q==1 for i in range(24) for j in range(24))
R=np.array([[int(R[i,j].p)//int(R[i,j].q) for j in range(24)] for i in range(24)])
assert (R@Gm@R.T==Gm).all() and (R@B==B@g28).all()
print('g on Gamma^{20,4}: charpoly',cpoly(R),'frame',frame(cpoly(R)),'order doubling',any((mp(R,12)@Gm)[i,i]%2 for i in range(24)))
# C = Gamma ∩ left, = coinvariant sublattice of Leech -> min norm>=4
np.save('gamma.npy',Gm); np.save('g.npy',R)
