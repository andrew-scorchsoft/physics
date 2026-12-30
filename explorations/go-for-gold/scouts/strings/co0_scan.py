"""Random walk in Co0 (automorphisms of the Leech lattice); eigenphase content of each class.
Heterotic on T^4 with no roots: massless left-moving phases = eigenphases of g on 20 left dims, plus 0.
A: g fixes a 4-plane (16 supercharges kept).  B: g rotates the right 4-plane by (a,a), order M (8 kept)."""
import numpy as np, random, itertools
from math import gcd, lcm
from collections import Counter
random.seed(1);np.random.seed(1)
Q={(i*i)%23 for i in range(23)}      # includes 0
# extended QR Golay code: words N+a, complement etc
rows=[]
for a in range(23):
    v=np.zeros(24,int)
    for i in range(23):
        if ((i-a)%23) in Q: v[i]=1
    v[23]=sum(v)%2
    rows.append(v)
B=[]
for v in rows+[np.ones(24,int)]:
    v=v.copy()%2
    for b,p in B:
        if v[p]: v=(v+b)%2
    if v.any(): B.append((v,int(np.nonzero(v)[0][0])))
assert len(B)==12,len(B)
code=[]
for bits in range(4096):
    v=np.zeros(24,int)
    for i in range(12):
        if bits>>i&1: v=v+B[i][0]
    code.append(v%2)
C={tuple(c) for c in code};wt=Counter(sum(c) for c in C);assert wt=={0:1,8:759,12:2576,16:759,24:1},wt
def pm(f): 
    P=np.zeros((24,24),int)
    for i in range(24): P[f(i),i]=1
    return P
inf=23
t=pm(lambda i:(i+1)%23 if i<23 else 23)
m=pm(lambda i:(2*i)%23 if i<23 else 23)
g=pm(lambda i:23 if i==0 else (0 if i==23 else (-pow(i,-1,23))%23))
def dl(i):
    if i in(0,23): return i
    return (pow(i,3,23)*pow(9,-1,23))%23 if i in Q else (9*pow(i,3,23))%23
d=pm(dl)
def ok(P): return all(tuple(P@b)in C for b,_ in B)
gens=[x for x in(t,m,g,d) if ok(x)];print('M24 gens ok',len(gens))
# sextet -> xi
tet=[0,1,2,3];oct_=[c for c in code if sum(c)==8 and all(c[i] for i in tet)]
S=[tet]+[[i for i in range(24) if c[i] and i not in tet] for c in oct_];assert len(S)==6
eta=np.eye(4)-0.5*np.ones((4,4))
X=np.zeros((24,24))
for j,s in enumerate(S): X[np.ix_(s,s)]=(-eta if j==0 else eta)
sg=[np.diag(1-2*b) for b,_ in B]
G=[x.astype(float) for x in gens]+[X]+[x.astype(float) for x in sg]
def phi(n): return sum(gcd(i,n)==1 for i in range(1,n+1))
def content(M):
    w=np.linalg.eigvals(M);a=np.angle(w)/(2*np.pi)%1
    cnt=Counter()
    for x in a:
        for q in range(1,100):
            if abs(x*q-round(x*q))<1e-5: cnt[q]+=1;break
        else: return None
    return tuple(sorted((q,c//phi(q)) for q,c in cnt.items()))
cls=Counter();M=np.eye(24)
for it in range(400000):
    M=M@G[random.randrange(len(G))]
    if it%4==0:
        M=np.round(M*8)/8
        c=content(M)
        assert c is not None,(np.abs(M@M.T-np.eye(24)).max(),)
        cls[c]+=1
print('distinct eigenvalue types',len(cls))
def kof(S,N): return next(k for k in range(1,N+1) if N%k==0 and all(x in S for x in range(0,N,k)))
def phs(cont,N): return {i*N//q for q,c in cont if c>0 for i in range(q) if gcd(i,q)==1}
resA={};resB={}
for c in cls:
    N=1
    for q,_ in c: N=lcm(N,q)
    D=dict(c)
    if D.get(1,0)>=4:
        S=phs(c,N)|{0};resA[c]=(N,kof(S,N),sorted(set(range(N))-S))
    for M_ in (2,3,4,6):
        need=4//phi(M_)
        if D.get(M_,0)>=need:
            r=[(q,e-(need if q==M_ else 0)) for q,e in c]
            L=phs(r,N)|{0};a=N//M_
            S={(x+y)%N for x in L for y in(0,a,-a)}
            resB[(c,M_)]=(N,kof(S,N),len(S))
print('A: 16 supercharges, classes',len(resA))
for c,(N,k,ms) in sorted(resA.items(),key=lambda t:(-t[1][1],-t[1][0])):
    if k>1: print(' N',N,'k',k,'missing',ms,'content',c)
print('B: 8 supercharges (needs a lattice check)')
for (c,M_),(N,k,l) in sorted(resB.items(),key=lambda t:(-t[1][1],-t[1][0]))[:40]: print(' N',N,'k',k,'phases present',l,'M',M_,'content',c)
