"""Does the k=24 candidate (Phi6^2 Phi12 Phi24^2) sit in the heterotic lattice Gamma^{4,20}?
W=ker Phi6(g) in Leech (rank 4). Need negative-definite rank-4 W' with q_{W'}=q_W equivariantly:
search W'=-W and a g-commuting isomorphism h of W*/W with q(hx) = -q(x) mod 2."""
src=open('co0_scan.py').read().split("def content")[0]
exec(src)
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
import sys
target=((6,2),(12,1),(24,2))
exec("def content"+open('co0_scan.py').read().split("def content")[1].split("cls=Counter")[0])
# Leech basis (coords scaled by sqrt8): 2*octads, (-3,1^23), 4(ei+ej)
gensL=[2*np.array(c) for c in code if sum(c)==8]
v=np.ones(24,int);v[0]=-3;gensL.append(v)
for i in range(24):
    for s in(1,-1):
        w=np.zeros(24,int);w[0]+=4;w[i]+=s*4
        if i: gensL.append(w)
w=np.zeros(24,int);w[0]=8;gensL.append(w)
def hnf(rows):
    A=[list(map(int,r)) for r in rows];n=len(A[0]);res=[]
    for c in range(n):
        while True:
            nz=[r for r in A if r[c]]
            if len(nz)<=1: break
            p=min(nz,key=lambda r:abs(r[c]))
            for r in A:
                if r is not p and r[c]:
                    f=r[c]//p[c]
                    for j in range(n): r[j]-=f*p[j]
        nz=[r for r in A if r[c]]
        if nz: res.append(nz[0]);A=[r for r in A if r is not nz[0]]
        A=[r for r in A if any(r)]
    return res
LB=np.array(hnf(gensL));Gr=LB@LB.T//8
print('Leech det',round(np.linalg.det(Gr)),'even',all(Gr[i,i]%2==0 for i in range(24)))
M=np.eye(24)
while True:
    M=np.round(M@G[random.randrange(len(G))]*8)/8
    if content(M)==target: break
T=np.rint(LB@M.T@np.linalg.inv(LB)).astype(int)   # rows: basis images
assert np.allclose(T@LB,LB@M.T)
def pol(T,co): 
    R=np.zeros_like(T)
    for c in co: R=R@T+c*np.eye(len(T),dtype=int)
    return R
P=pol(T,[1,-1,1])   # Phi6
K=Matrix(P.T.tolist()).nullspace()  # row vectors x with xP=0
K=[ (v*__import__('sympy').ilcm(*[t.q for t in v])) for v in K]
# saturate: kernel lattice
Km=np.array([[int(t) for t in v] for v in K])
# primitive closure via hnf of dual trick: use integer kernel through unimodular reduction
def intker(P):
    n=len(P);A=np.hstack([P,np.eye(n,dtype=int)]).astype(object);r=0
    for c in range(P.shape[1]):
        while True:
            nz=[i for i in range(r,n) if A[i,c]]
            if len(nz)<=1: break
            p=min(nz,key=lambda i:abs(A[i,c]))
            for i in nz:
                if i!=p: A[i]=A[i]-(A[i,c]//A[p,c])*A[p]
        if nz: A[[r,nz[0]]]=A[[nz[0],r]];r+=1
    return A[r:,P.shape[1]:].astype(int)
W=intker(P);print('rank W',len(W))
GW=W@Gr@W.T;print('Gram W\n',GW,'det',round(np.linalg.det(GW)))
TW=np.rint(W@T@Gr@W.T@np.linalg.inv(GW)).astype(int);assert (TW@W==W@T).all()
print('invariants',smith_normal_form(Matrix(GW.tolist()),domain=ZZ))
np.savez('W.npz',GW=GW,TW=TW)
# discriminant group elements y (row, dual basis coords) ; x=y GW^-1 in basis W
import itertools
d=round(np.linalg.det(GW));Gi=np.rint(d*np.linalg.inv(GW)).astype(int)
# reps: enumerate Z^4 mod rowspace(GW)
def red(y,H):
    y=list(map(int,y))
    for r in H:
        c=next(j for j in range(4) if r[j]);f=y[c]//r[c]
        for j in range(4): y[j]-=f*r[j]
    return tuple(y)
H=hnf(GW);H=[[x*(1 if r[next(j for j in range(4) if r[j])]>0 else -1) for x in r] for r in H]
els=[];rng=[range(next(x for x in r if x)) for r in H]
els=list(itertools.product(*rng));print('|disc|',len(els))
q=lambda y:(np.array(y)@Gi@np.array(y))%(2*d)
# action of g on dual coords: x->x TW ; y=x GW -> y GW^-1 TW GW
Td=np.rint(np.linalg.inv(GW)@TW@GW).astype(int)
gens4=[tuple(np.eye(4,dtype=int)[i]) for i in range(4)]
qs={e:int(q(e)) for e in els}
bil=lambda a,b:int(np.array(a)@Gi@np.array(b))%d
# equivariant hom determined on Z[g]-module generators e0, and another
act=lambda y:red(np.array(y)@Td,H)
def span(gs):
    S={(0,0,0,0)}
    ch=True
    while ch:
        ch=False
        for s in list(S):
            for x in gs:
                t=red(np.array(s)+np.array(x),H)
                if t not in S: S.add(t);ch=True
    return S
pair=next((a,b) for a in els for b in els if len(span([a,act(a),b,act(b)]))==len(els))
print('module gens',pair)
from sympy import Matrix as SM
a,b=pair;ga,gb=act(a),act(b)
A4=[a,ga,b,gb]
# check a map by full table: words i a + j ga + k b + l gb
def table(A,B):
    ex=[max(1,next(m for m in range(1,d+1) if red(m*np.array(z),H)==(0,0,0,0))) for z in A]
    mp={}
    for co in itertools.product(*[range(e) for e in ex]):
        s=red(sum(c*np.array(z) for c,z in zip(co,A)),H);t=red(sum(c*np.array(z) for c,z in zip(co,B)),H)
        if mp.setdefault(s,t)!=t: return None
    return mp
found=False
ca=[x for x in els if (qs[x]+qs[a])%(2*d)==0 and (bil(x,act(x))+bil(a,ga))%d==0]
cb=[x for x in els if (qs[x]+qs[b])%(2*d)==0 and (bil(x,act(x))+bil(b,gb))%d==0]
print('cands',len(ca),len(cb))
for x in ca:
    for y in cb:
        if (bil(x,y)+bil(a,b))%d or (bil(act(x),y)+bil(ga,b))%d: continue
        mp=table(A4,[x,act(x),y,act(y)])
        if mp and len(set(mp.values()))==len(els) and all((qs[mp[e]]+qs[e])%(2*d)==0 for e in els) and all(mp[act(e)]==act(mp[e]) for e in els):
            found=True;break
    if found: break
print('equivariant anti-isometry of W*/W found:',found, (x,y) if found else '')
