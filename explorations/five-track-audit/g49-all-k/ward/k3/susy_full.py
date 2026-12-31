"""For coefficient vector c, find all (rho,v,V-coefs) with sum rho_i d_iV = M v, exactly mod p.
V = sum_k y_k V_k over six invariant quartics [XX]^2,[Xa]^2,wXXwb,WW,WB,BB. v = general quadratic (weight-restricted)."""
import numpy as np, itertools
from collections import defaultdict
from model import *
from kernel import rows, rank_sparse
def basis_null(piv,n,p):
    free=[j for j in range(n) if j not in piv]; out=[]
    ks=sorted(piv,reverse=True)
    for f in free:
        v={f:1}
        for k in ks:
            s=sum(c*v[j] for j,c in piv[k].items() if j!=k and j in v)%p
            if s: v[k]=(-s)%p
        out.append(v)
    return out
# weights: su4 (4 eps_A, mod sum), sl2L, sl2R, gl2 (2)
def wt(b):
    v=np.zeros(4+1+1+K,int); t=b[0]
    ga=lambda g:(np.eye(K,dtype=int)[g[0]]-np.eye(K,dtype=int)[g[1]])
    if t=='X': A,Bb=pairs[b[1]]; v[A]-=1; v[Bb]-=1; v[:4]*=2; v[:4]+=1; v[6:]=-ga(gl[b[2]])   # X_AB lower, traceless normalised x2
    if t=='a': v[4]=1-2*b[1]; v[5]=1-2*b[2]; v[6:]=-ga((Slk+[(0,0)]*(K-1))[b[3]])
    if t=='w': v[5]=1-2*b[1]; v[6+b[2]]=1
    if t=='wb': v[5]=1-2*b[1]; v[6+b[2]]=-1
    if t=='l': v[5]=1-2*b[1]; v[b[2]]-=4; v[:4]+=1; v[6:]=-ga(gl[b[3]])
    if t=='t': v[4]=1-2*b[1]; v[b[2]]+=4; v[:4]-=1; v[6:]=-ga((Slk+[(0,0)]*(K-1))[b[3]])
    if t=='m': v[b[1]]+=4; v[:4]-=1; v[6+b[2]]=1
    if t=='mb': v[b[1]]+=4; v[:4]-=1; v[6+b[2]]=-1
    if t in('X',): v[:4]*=1
    return v
WB=[wt(b) for b in bos]; WF=[wt(f) for f in fer]
# X: 2*(-e_A-e_B)+1 ; l: -4e_A+1 ; t: 4e_A-1. scale X to match: -4e_A-4e_B+2
WB=[np.concatenate([w[:4]*2,w[4:]]) if b[0]=='X' else w for b,w in zip(bos,WB)]
# check M is weight neutral
for bb in BL:
    for (i,f,g) in bb: assert not (WB[i]+WF[f]+WF[g]).any(),(bos[i],fer[f],fer[g],WB[i]+WF[f]+WF[g])
quads=defaultdict(list)
for i in range(nb):
    for j in range(i,nb): quads[tuple(WB[i]+WB[j])].append((i,j))
G=[grad(V) for V in VV]
def solve(c,p,rho):
    """returns nullspace in unknowns (v-monomials, y_k)"""
    k0=next(iter(rho)); q=WB[k0//nf]-WF[k0%nf]   # w(x)=q+w(psi)
    for k in rho: assert (WB[k//nf]-WF[k%nf]==q).all()
    unk={}
    eq=defaultdict(dict)
    for be in range(nf):
        for m in quads.get(tuple(WF[be]-q),[]): unk[(be,m)]=len(unk)
    ny=len(unk)
    for (be,m),u in unk.items():
        for cc,b in zip(c,BL):
            for (i,al) in Mcol[id(b)][be]:
                r=eq[al,tuple(sorted(m+(i,)))]; r[u]=r.get(u,0)-cc*b[i,al,be]
    for k in range(6):
        for kk,val in rho.items():
            i,al=divmod(kk,nf)
            for mon,g in G[k][i].items():
                r=eq[al,mon]; r[ny+k]=r.get(ny+k,0)+val*g
    piv=rank_sparse(eq.values(),p)
    ns=basis_null(piv,ny+6,p)
    inv={v:k for k,v in unk.items()}
    return ns,inv,ny
Mcol={id(b):defaultdict(list) for b in BL}
for b in BL:
    for (i,al,be) in b: Mcol[id(b)][be].append((i,al))
def weightvecs(ker):
    """split kernel vectors by weight"""
    out=[]
    for v in ker:
        d=defaultdict(dict)
        for k,x in v.items(): d[tuple(WB[k//nf]-WF[k%nf])][k]=x
        out+=list(d.items())
    return out
def analyse(c,p=1000003,verb=True):
    piv=rank_sparse(rows(c).values(),p); ker=basis_null(piv,nb*nf,p)
    wv=weightvecs(ker); res=[]
    for q,r in wv:
        ns,inv,ny=solve(c,p,r)
        ys=[[ (n.get(ny+k,0)) for k in range(6)] for n in ns]
        res.append((q,len(r),len(ns),ys))
    return len(ker),res
def rat(x,p):
    for d in range(1,400):
        n=x*d%p
        if n<400: return f"{n}/{d}"
        if p-n<400: return f"-{p-n}/{d}"
    return str(x)

if __name__=="__main__":
    import time; t0=time.time(); p=1000003; c=(1,)*6
    piv=rank_sparse(rows(c).values(),p); kr=basis_null(piv,nb*nf,p); print("K",K,"cubic nullity",len(kr),"unknowns",nb*nf,round(time.time()-t0,1),flush=True)
    for q,r in weightvecs(kr):
        ns,inv,ny=solve(c,p,r); print("charge rho",len(r),"solutions",len(ns),[[rat(n.get(ny+k,0)*pow(n[ny+5],-1,p)%p,p) for k in range(6)] for n in ns],round(time.time()-t0,1),flush=True)
