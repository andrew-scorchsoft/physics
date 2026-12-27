"""Real forms, higher Lorentz spins in V: V=(2,1)X+(3,2)Y+(4,1)Z+conj. Necessary local tests: order 7,9 at 1, order 5,7 at z_L."""
from core import *
from formal import parts,p
from flint import nmod_mat
import itertools,time,sys
R={'1':sm(1,1,0),'5':F5,'5b':F5b,'10':F10,'10b':neg(F10)}; nm=list(R)
rng=np.random.default_rng(5); NP=70
X=rng.integers(1,p-1,size=(NP,6)).astype(object)
def pw(ws):   # power sums of weight list at points: array [k]
    A=(X@np.array(ws,dtype=object).T)%p; r=np.ones(A.shape,dtype=object); o=[]
    for k in range(10): o.append(r.sum(1)%p); r=r*A%p
    return o
pc={}
for (a,b) in ((1,0),(2,1),(3,0)):
    for k in nm: pc[(a,b,k)]=(pw(lor(a,b,R[k])),pw(lor(b,a,neg(R[k]))))
T1=(pw(lor(1,0,FAM)),pw(lor(0,1,neg(FAM))))
def span(rows,t):
    fl=[int(x) for r in rows for x in r]
    return nmod_mat(len(rows),NP,fl,p).rank()==nmod_mat(len(rows)+1,NP,fl+[int(x) for x in t],p).rank()
def prods(P,L):
    out=[]
    for q in L:
        r=np.ones(NP,dtype=object)
        for j in q: r=r*P[j]%p
        out.append(r)
    return out
def zparts(k,gens):
    if k==0: yield (); return
    for i,g in enumerate(gens):
        if g[1]<=k:
            for r in zparts(k-g[1],gens[i:]): yield (g,)+r
gens=[('u',j) for j in range(1,6)]+[('v',j) for j in range(2,6)]
Z5=list(zparts(5,gens))
def check(c):
    P=[0]*10;U=[0]*10;W=[0]*10
    for key,m in c.items():
        for k in range(10):
            U[k]=(U[k]+m*pc[key][0][k])%p; W[k]=(W[k]+m*pc[key][1][k])%p
    P=[(x+y)%p for x,y in zip(U,W)]
    tgt=lambda k:(T1[0][k]+T1[1][k])%p
    if not span(prods(P,list(parts(7))),tgt(7)): return 0
    G={('u',j):U[j] for j in range(1,6)}|{('v',j):W[j] for j in range(2,6)}
    # E near z_L = -(chi_a+chi_b)(F-Fb): leading order 5 ~ F5(k); get F5 from (0,0)F
    if not span(prods(G,Z5),F5P): return 1
    if not span(prods(P,list(parts(9))),tgt(9)): return 2
    return 3
F5P=pw(lor(0,0,FAM))[5]
if __name__=="__main__":
    lim=float(sys.argv[1]); t=time.time(); cnt=[0]*4; hits=[]
    keys=[(1,0,k) for k in nm]+[(2,1,k) for k in nm]+[(3,0,k) for k in nm]
    dim=[2*len(R[k[2]])*{(1,0):2,(2,1):6,(3,0):4}[k[:2]] for k in keys]
    r2=np.random.default_rng(11); seen=set()
    while time.time()-t<lim:
        m=tuple(int(x) for x in (r2.integers(0,4,15)*(r2.random(15)<0.35)))
        if m in seen or not any(m[5:]) or not any(m[i] for i in range(15) if i%5): continue
        seen.add(m)
        if sum(a*b for a,b in zip(m,dim))>700: continue
        c={k:a for k,a in zip(keys,m) if a}; r=check(c); cnt[r]+=1
        if r>=1: hits.append((r,sum(a*b for a,b in zip(m,dim)),c)); print(r,hits[-1][1],c,flush=True)
    print("tested",sum(cnt),"stage counts",cnt)
