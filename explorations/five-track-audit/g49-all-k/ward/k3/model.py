"""Own integer model of the k=2,N=1 D(-1)/D3 matrix action, complexified light-cone/matrix-unit basis.
No repository code is imported. c=(c1..c6): llX, ththX, mbXmu, th a l, w l mub, mu l wb."""
import itertools, numpy as np
from collections import defaultdict
pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def perm_sign(p):
    s=1;p=list(p)
    for i in range(len(p)):
        for j in range(i): s*= -1 if p[j]>p[i] else 1
    return s
eps4={p:perm_sign(p) for p in itertools.permutations(range(4))}
e2={(0,1):1,(1,0):-1}
import os
K=int(os.environ.get("KK","3"))
gl=[(i,j) for i in range(K) for j in range(K)]
U=[np.array([[int((i,j)==g) for j in range(K)] for i in range(K)]) for g in gl]
Slk=[(i,j) for i in range(K) for j in range(K) if i!=j]
Sl=[U[gl.index(g)] for g in Slk]+[np.diag([1 if i==m else -1 if i==m+1 else 0 for i in range(K)]) for m in range(K-1)]
NS=K*K-1
bos=[('X',p,g) for p in range(6) for g in range(K*K)]+[('a',al,ad,s) for al in range(2) for ad in range(2) for s in range(NS)]\
   +[('w',ad,i) for ad in range(2) for i in range(K)]+[('wb',ad,i) for ad in range(2) for i in range(K)]
fer=[('l',ad,A,g) for ad in range(2) for A in range(4) for g in range(K*K)]+[('t',al,A,s) for al in range(2) for A in range(4) for s in range(NS)]\
   +[('m',A,i) for A in range(4) for i in range(K)]+[('mb',A,i) for A in range(4) for i in range(K)]
B={b:i for i,b in enumerate(bos)}; F={f:i for i,f in enumerate(fer)}
nb,nf=len(bos),len(fer); print('nb,nf',nb,nf)
def Xlow(p):   # X_{AB} component matrix (antisym)
    A,Bb=pairs[p]; return [(A,Bb,1),(Bb,A,-1)]
def Xup(p):    # 1/2 eps^{ABCD}X_CD
    C,D=pairs[p]; return [(q[0],q[1],s) for q,s in eps4.items() if (q[2],q[3])==(C,D)]
g6=np.zeros((6,6),int)
for i,j,s in [(0,5,1),(1,4,-1),(2,3,1)]: g6[i,j]=g6[j,i]=s
def blocks():
    """six dicts: (boson,f1,f2)->coef for bilinear sum coef*x*psi1 psi2 antisymmetrised"""
    out=[]
    def anti(d):
        r=defaultdict(int)
        for (b,i,j),v in d.items(): r[b,i,j]+=v; r[b,j,i]-=v
        return {k:v for k,v in r.items() if v}
    d=defaultdict(int)
    for p in range(6):
        for g in range(K*K):
            for (A,Bb,s) in Xup(p):
                for (x,y),e in e2.items():
                    for g1 in range(K*K):
                        for g2 in range(K*K):
                            t=np.trace(U[g1]@(U[g]@U[g2]-U[g2]@U[g]))
                            if t: d[B['X',p,g],F['l',x,A,g1],F['l',y,Bb,g2]]+=int(t)*e*s
    out.append(anti(d)); d=defaultdict(int)
    for p in range(6):
        for g in range(K*K):
            for (A,Bb,s) in Xlow(p):
                for (x,y),e in e2.items():
                    for g1 in range(NS):
                        for g2 in range(NS):
                            t=np.trace(Sl[g1]@(U[g]@Sl[g2]-Sl[g2]@U[g]))
                            if t: d[B['X',p,g],F['t',x,A,g1],F['t',y,Bb,g2]]+=int(t)*e*s
    out.append(anti(d)); d=defaultdict(int)
    for p in range(6):
        for g,(i,j) in enumerate(gl):
            for (A,Bb,s) in Xlow(p): d[B['X',p,g],F['mb',A,j],F['m',Bb,i]]+=s
    out.append(anti(d)); d=defaultdict(int)
    for (al,be),e in e2.items():
        for (ad,bd),f in e2.items():
            for s in range(NS):
                for A in range(4):
                    for g1 in range(NS):
                        for g2 in range(K*K):
                            t=np.trace((Sl[g1]@Sl[s]-Sl[s]@Sl[g1])@U[g2])
                            if t: d[B['a',be,ad,s],F['t',al,A,g1],F['l',bd,A,g2]]+=int(t)*e*f
    out.append(anti(d)); d=defaultdict(int)
    for (ad,bd),f in e2.items():
        for A in range(4):
            for g,(i,j) in enumerate(gl): d[B['w',ad,i],F['l',bd,A,g],F['mb',A,j]]+=f
    out.append(anti(d)); d=defaultdict(int)
    for (ad,bd),f in e2.items():
        for A in range(4):
            for g,(i,j) in enumerate(gl): d[B['wb',ad,j],F['l',bd,A,g],F['m',A,i]]+=f
    out.append(anti(d))
    return out
BL=blocks()
# ---- polynomials: dict sorted-tuple->int
def padd(p,q,s=1):
    for k,v in q.items(): p[k]=p.get(k,0)+s*v
    return p
def pmul(p,q):
    r=defaultdict(int)
    for k,v in p.items():
        for l,u in q.items(): r[tuple(sorted(k+l))]+=u*v
    return {k:v for k,v in r.items() if v}
def mm(P,Q):
    R=[[{} for j in range(K)] for i in range(K)]
    for i in range(K):
        for j in range(K):
            for l in range(K): padd(R[i][j],pmul(P[i][l],Q[l][j]))
    return R
def madd(P,Q,s=1): return [[padd(dict(P[i][j]),Q[i][j],s) for j in range(K)] for i in range(K)]
def tr(P):
    r={}
    for i in range(K): padd(r,P[i][i])
    return r
def comm(P,Q): return madd(mm(P,Q),mm(Q,P),-1)
Xm=[[[{(B['X',p,K*i+j],):1} for j in range(K)] for i in range(K)] for p in range(6)]
def am(al,ad):
    r=[[{} for _ in range(K)] for _ in range(K)]
    for s in range(NS):
        for i in range(K):
            for j in range(K):
                if Sl[s][i,j]: r[i][j]=padd(r[i][j],{(B['a',al,ad,s],):int(Sl[s][i,j])})
    return r
Am=[[am(al,ad) for ad in range(2)] for al in range(2)]
def Wm(ad,bd): # col wb_ad , row w_bd  (k x k), symmetrised (x2)
    r=[[{} for _ in range(K)] for _ in range(K)]
    for i in range(K):
        for j in range(K):
            r[i][j]=padd({tuple(sorted((B['wb',ad,i],B['w',bd,j]))):1},{tuple(sorted((B['wb',bd,i],B['w',ad,j]))):1})
    return r
def Bm(ad,bd): # eps^{al be} a_{al ad} a_{be bd}, symmetrised
    r=[[{} for _ in range(K)] for _ in range(K)]
    for (al,be),e in e2.items():
        r=madd(r,mm(Am[al][ad],Am[be][bd]),e); r=madd(r,mm(Am[al][bd],Am[be][ad]),e)
    return r
W=[[Wm(i,j) for j in range(2)] for i in range(2)]; Bq=[[Bm(i,j) for j in range(2)] for i in range(2)]
def con(P,Q):
    r={}
    for (a,b),e in e2.items():
        for (c,d),f in e2.items(): padd(r,tr(mm(P[a][c],Q[b][d])),e*f)
    return r
def potentials():
    V1={};V2={};V3={}
    cXX={(p,q):comm(Xm[p],Xm[q]) for p in range(6) for q in range(6)}
    for p in range(6):
        for q in range(6):
            for r in range(6):
                for s in range(6):
                    if g6[p,r]*g6[q,s]: padd(V1,tr(mm(cXX[p,q],cXX[r,s])),int(g6[p,r]*g6[q,s]))
    for p in range(6):
        for q in range(6):
            if not g6[p,q]: continue
            for (al,be),e in e2.items():
                for (ad,bd),f in e2.items():
                    padd(V2,tr(mm(comm(Xm[p],Am[al][ad]),comm(Xm[q],Am[be][bd]))),int(e*f*g6[p,q]))
            XX=mm(Xm[p],Xm[q])
            for (ad,bd),f in e2.items():
                for i in range(K):
                    for j in range(K):
                        padd(V3,pmul({tuple(sorted((B['w',ad,i],B['wb',bd,j]))):f*int(g6[p,q])},XX[i][j]))
    cl=lambda d:{k:v for k,v in d.items() if v}
    return [cl(z) for z in (V1,V2,V3,con(W,W),con(W,Bq),con(Bq,Bq))]
VV=potentials()
def grad(P):
    g=[defaultdict(int) for _ in range(nb)]
    for k,v in P.items():
        for i in set(k):
            l=list(k); l.remove(i); g[i][tuple(l)]+=v*k.count(i)
    return g
def Mat(x,c,p=None):
    M=np.zeros((nf,nf),dtype=object if p else complex)
    for cc,b in zip(c,BL):
        for (i,f,g),v in b.items(): M[f,g]+=cc*v*x[i]
    return M%p if p else M
