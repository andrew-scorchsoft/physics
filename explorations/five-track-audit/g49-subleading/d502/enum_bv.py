from bv import *
from functools import lru_cache
spec={}
for n in B+F:
    k=tuple(x for x in n if not isinstance(x,int)); spec.setdefault(k,[]).append(n)
sp=sorted(spec,key=str)
def torus(n):
    i=info[n]; v=i[5]; return (i[4],v[0]-v[3],v[1]-v[3],v[2]-v[3])
def contents(w2,gh):
    others=[s for s in sp if s!=('g',)]; out=[]
    def rec(i,left,g,ch,cur):
        if left<0: return
        if i==len(others):
            ng=gh-g
            if left==0 and ch==0 and ng>=0:
                out.append(tuple(cur+([(('g',),ng)] if ng else [])))
            return
        par,w,gg,c,_,_=info[spec[others[i]][0]]; eff=w+gg
        mx=len(spec[others[i]]) if par else 99
        k=0
        while k<=mx and k*eff<=left:
            rec(i+1,left-k*eff,g+k*gg,ch+k*c,cur+([(others[i],k)] if k else [])); k+=1
    rec(0,w2+gh,0,0,[])
    return out
@lru_cache(None)
def sub(s,k):
    """monomials of degree k in species s: list (bos idx multiset, mask, torus)"""
    ns=spec[s]; par=info[ns[0]][0]; res=[]
    it=itertools.combinations(ns,k) if par else itertools.combinations_with_replacement(ns,k)
    for c in it:
        t=tuple(map(sum,zip(*[torus(n) for n in c]))) if k else (0,)*4
        res.append((c,t))
    return res
def monos(content):
    """zero torus weight monomials"""
    lists=[sub(s,k) for s,k in content]
    lists.sort(key=len)
    cur=[((), (0,0,0,0))]
    # meet in the middle: combine all but last then hash
    for L in lists[:-1]:
        cur=[(c+d,tuple(map(int.__add__,t,u))) for c,t in cur for d,u in L]
    h={}
    for d,u in lists[-1]: h.setdefault(tuple(-x for x in u),[]).append(d)
    out=[]
    for c,t in cur:
        for d in h.get(t,()):
            ex=[0]*nB; m=0
            for n in c+d:
                if n in bi: ex[bi[n]]+=1
                else: m|=1<<fi[n]
            out.append((tuple(ex),m))
    return out
if __name__=="__main__":
    for gh in (-1,0,1):
        C=contents(12,gh); tot=0;mx=0
        import time; t0=time.time()
        for c in C:
            n=len(monos(c)); tot+=n; 
            if n>mx: mx=n;arg=c
        print(gh,len(C),tot,mx,arg,time.time()-t0)
