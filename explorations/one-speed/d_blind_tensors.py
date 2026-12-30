"""Counts of two-derivative kinetic terms allowed by the hypercubic group W4 (order 384).
Vector gauge field and linearised graviton, with and without gauge invariance."""
import numpy as np, itertools as it
rng=np.random.default_rng(0)
G=[np.diag(s)@np.eye(4)[list(p)] for p in it.permutations(range(4)) for s in it.product((1,-1),repeat=4)]
ps=[(a,b) for a in range(4) for b in range(a,4)]
def sym(R):   # action on symmetric tensors, h_ab components a<=b, orthonormal basis
    B=[]
    for a,b in ps:
        m=np.zeros((4,4));m[a,b]=m[b,a]=1 if a==b else 2**-.5;B.append(m)
    return np.array([[np.sum(x*(R@y@R.T)) for y in B] for x in B]),B
S=[sym(R)[0] for R in G];B=sym(np.eye(4))[1]
sq=lambda M:np.trace(M)**2/2+np.trace(M@M)/2       # character of Sym^2
print("W4 invariants: E^2 form for a scalar =",round(np.mean([np.trace(s) for s in S])),
 "; F F terms =",round(np.mean([sq(np.array([[R[a,c]*R[b,d]-R[a,d]*R[b,c] for c,d in it.combinations(range(4),2)] for a,b in it.combinations(range(4),2)])) for R in G])))
print("graviton two-derivative terms, W4 only =",round(np.mean([sq(s)*np.trace(s) for s in S])))
BM=np.array(B).reshape(10,16)
def so4():
    c=[]
    for _ in range(40000):
        q,r=np.linalg.qr(rng.normal(size=(4,4)));q=q*np.sign(np.diag(r));s=BM@np.kron(q,q)@BM.T;c.append(sq(s)*np.trace(s))
    return np.mean(c),np.std(c)/len(c)**.5
print("same with full O(4) (Haar average) = %.2f +- %.2f"%so4())
# K(p)_{ij} = sum K_{ij,m} (p p)_m, i,j sym-tensor labels; impose K(p).(p xi)=0 for all p, xi
pairs=[(i,j) for i in range(10) for j in range(i,10)];n=len(pairs)*10;rows=[]
for _ in range(40):
    p=rng.normal(size=4);P=np.array([p@b@p for b in B])
    for c in range(4):
        x=np.zeros(4);x[c]=1;h=np.outer(p,x)+np.outer(x,p);hv=np.array([np.sum(h*b) for b in B])
        M=np.zeros((10,n))
        for k,(i,j) in enumerate(pairs):
            M[i,10*k:10*k+10]+=hv[j]*P
            if i!=j:M[j,10*k:10*k+10]+=hv[i]*P
        rows.append(M)
A=np.vstack(rows);u,s,vt=np.linalg.svd(A.T@A);nul=vt[s<1e-8*s[0]]
print("graviton terms invariant under linearised diffeos =",len(nul))
# W4 average on that null space
ix={}
for k,(i,j) in enumerate(pairs):ix[i,j]=ix[j,i]=k
def act(v,s):
    T=np.zeros((10,10,10))
    for (i,j),k in ix.items():T[i,j]=v[10*k:10*k+10]
    T=np.einsum('ia,jb,mc,abc->ijm',s,s,s,T,optimize=['einsum_path',(0,3),(0,2),(0,1)]);return np.concatenate([T[i,j] for i,j in pairs])
av=np.array([[np.dot(w,np.mean([act(v,s) for s in S],0)) for v in nul] for w in nul])
print("  of which W4 invariant =",round(np.trace(av)))
