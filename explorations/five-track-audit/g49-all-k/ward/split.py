"""(1) most general weight-neutral quartic V compatible with one/all supercharges at fixed Yukawas (no covariance assumed).
   (2) split SU(2)/trace blocks: 9 Yukawa coefs; show central deformation family."""
import sys
from susy_full import *
from model import *
p=1000003
def allquartics():
    q=[]
    byw=defaultdict(list)
    for w,l in quads.items():
        for m in l: byw[w].append(m)
    s=set()
    for w,l in byw.items():
        for m in l:
            for n in byw.get(tuple(-np.array(w)),[]): s.add(tuple(sorted(m+n)))
    return sorted(s)
Q4=allquartics(); print("weight-0 quartic monomials",len(Q4))
def solveV(blockcoefs,rhos,drop=lambda m:False):
    """blockcoefs list of (coef,blockdict). unknown V monomials + v for every rho; returns projection dim on V and null vectors"""
    Q=[m for m in Q4 if not drop(m)]
    unk={('V',m):i for i,m in enumerate(Q)}
    # order: want V unknowns last -> free ones among V. eliminate v first
    n0=0; vunk={}
    eqs=[]
    tot=len(Q)
    for r_i,rho in enumerate(rhos):
        k0=next(iter(rho)); q=WB[k0//nf]-WF[k0%nf]
        for be in range(nf):
            for m in quads.get(tuple(WF[be]-q),[]): vunk[r_i,be,m]=len(vunk)
    nv=len(vunk)
    eq=defaultdict(dict)
    for (r_i,be,m),u in vunk.items():
        for cc,b in blockcoefs:
            for (i,al) in MC[id(b)][be]:
                r=eq[r_i,al,tuple(sorted(m+(i,)))]; r[u]=(r.get(u,0)-cc*b[i,al,be])
    for r_i,rho in enumerate(rhos):
        byb=defaultdict(list)
        for kk,val in rho.items(): byb[kk//nf].append((kk%nf,val))
        for j,m in enumerate(Q):
            for i in set(m):
                if i in byb:
                    l=list(m); l.remove(i); mult=m.count(i)
                    for al,val in byb[i]:
                        r=eq[r_i,al,tuple(l)]; r[nv+j]=r.get(nv+j,0)+val*mult
    piv=rank_sparse(eq.values(),p)
    ns=basis_null(piv,nv+len(Q),p)
    return [{Q[k-nv]:v for k,v in n.items() if k>=nv} for n in ns]
MC={}
def reg(b):
    d=defaultdict(list)
    for (i,al,be) in b: d[be].append((i,al))
    MC[id(b)]=d; return b
def rowsB(bc):
    r=defaultdict(dict)
    for cc,b in bc:
        for (i,f,g),v in b.items():
            if f<g:
                for al in range(nf):
                    if al in (f,g): continue
                    t=tuple(sorted((al,f,g))); s=1 if al<f or al>g else -1
                    k=i*nf+al; r[t][k]=r[t].get(k,0)+s*cc*v
    return r
def ker(bc):
    piv=rank_sparse(rowsB(bc).values(),p); return basis_null(piv,nb*nf,p)
if __name__=="__main__":
    bc=[(1,reg(b)) for b in BL]
    K=[r for _,r in weightvecs(ker(bc))]
    print("supercharges",len(K))
    ref={}
    for k,v in zip((16,-8,32,4,-4,1),VV): padd(ref,v,k)
    for n in (1,2,8):
        ns=solveV(bc,K[:n]); print("supercharges imposed",n,"dim space of allowed V",len(ns),flush=True)
    keep=ns
    # identify: span of ref and (tr W)^2
    trW={}
    for (a,b),e in e2.items():
        for (c_,d),f in e2.items(): padd(trW,pmul(tr(W[a][c_]),tr(W[b][d])),e*f)
    def rk(L):
        ks={m:i for i,m in enumerate(Q4)}
        return len(rank_sparse([{ks[m]:v for m,v in x.items() if v} for x in L],p))
    print("rank{allowed}=",rk(keep)," +ref:",rk(keep+[ref])," +trW^2:",rk(keep+[ref,trW]), "ref,trW2 rank",rk([ref,trW]))
    for n,V in enumerate(VV): print(" +V%d alone:"%(n+1),rk(keep+[V]))
