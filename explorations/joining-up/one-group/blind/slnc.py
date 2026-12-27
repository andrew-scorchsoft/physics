"""SL(n,C): V given by weights on first factor. usage in other scripts: run(Vw, D)."""
from core import *
from math import comb
def A3e(n,i): return sum((-1)**(r-1)*r*r*comb(n,i-r) for r in range(1,i+1))
def monos(n,D,both=True):
    gens=[]
    for i in range(1,n):
        d=min(i,n-i)
        if d<=D:
            gens.append(('V',i,d)); 
            if both: gens.append(('W',i,d))
    out=[]
    def rec(s,rem,cur):
        out.append(tuple(cur))
        for k in range(s,len(gens)):
            if gens[k][2]<=rem: rec(k,rem-gens[k][2],cur+[gens[k]])
    rec(0,D,[]); return out[1:]
def dualm(m,n): return tuple(sorted((t,n-i,d) for t,i,d in m))
def conjm(m): return tuple(sorted(({'V':'W','W':'V'}[t],i,d) for t,i,d in m))
def run(Vw,D,verbose=True,filt=None,anom=True,complexG=True,give=False):
    n=len(Vw); eV=ext(Vw,n-1) if n<=16 else None
    if eV is None:
        k=min(D,n//2); e=ext(Vw,k); eV=[None]*n
        for i in range(k+1): eV[i]=e[i]
        for i in range(1,k+1): eV[n-i]=dual(e[i])
    eW=[None if x is None else swap(x) for x in eV]
    ch={('V',i):x for i,x in enumerate(eV)}|{('W',i):x for i,x in enumerate(eW)}
    seen=set(); rows=[]; labels=[]; cache={():ONE}
    for m in monos(n,D,complexG):
        m=tuple(sorted(m)); 
        if m in seen: continue
        cl={m,dualm(m,n)}
        if complexG: cl|={conjm(x) for x in list(cl)}
        seen|=cl
        if m==dualm(m,n): continue
        if filt and not filt(m): continue
        c=ONE
        for g in m: c=mul(c,ch[(g[0],g[1])])
        a1=a2=0; dims=[comb(n,i) for _,i,_ in m]
        for q,(t,i,_) in enumerate(m):
            o=1
            for r,dd in enumerate(dims):
                if r!=q:o*=dd
            if t=='V': a1+=A3e(n,i)*o
            else: a2+=A3e(n,i)*o
        o=odd(c); real=False
        if complexG:
            if conjm(m)==m: real=True
            else: o=add(o,swap(o)); a1+=a2
        u,v=dom(o); r={int(k):int(x) for k,x in zip(u,v)}
        if anom and a1: r['A3']=a1
        rows.append({(-1 if k=='A3' else k):x for k,x in r.items()}); labels.append((m,real,a1))
    u,v=dom(Echar()); E={int(k):int(x) for k,x in zip(u,v)}
    N=order_of(E,rows,verbose)
    return (N,rows,labels,E) if give else N
