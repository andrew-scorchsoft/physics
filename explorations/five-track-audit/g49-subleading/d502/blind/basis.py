from alg import *
from functools import lru_cache
GR=['w','b','x','ms','ns','ls','cs','y','F','g','m','n','l','c','ws','bs','xs']
def ginfo(g): return INFO[GROUPS[g][0]][:3]   # w2, gh, charge
def sectors(W2,gh):
    """degree vectors over GR with 2*weight=W2, ghost number gh, charge 0"""
    out=[]
    order=[g for g in GR if g!='y']
    def rec(i,left,cur):
        # y contributes -1 each; number of y fixed at end
        if i==len(order):
            ny=-left+0
            return
        
    res=[]
    # count: total = sum(w2*n) - ny = W2, gh: nc - nanti -2ncs + ny = gh
    # => net weight for antifields with one y attached: w2-1 ; cs with two: 6 ; c attached -> reduces y by one: +1... handle by effective weights
    # ny = gh - nc + nanti + 2ncs ; W2 = sum w2 n - ny
    # eff weight: field w2; antifield w2-1; cs 8-2; c 0+1 ; const: W2+gh = sum eff
    eff={}
    for g in order:
        w2,h,q=ginfo(g); eff[g]=w2+h
    tot=W2+gh
    def rec2(i,left,cur,q):
        if i==len(order):
            if left==0 and q==0:
                d=dict(zip(order,cur)); ny=gh-sum(ginfo(g)[1]*d[g] for g in order)
                if ny>=0: d['y']=ny; res.append(tuple(d[g] for g in GR))
            return
        g=order[i]; w2,h,qq=ginfo(g); odd=GROUPS[g][0][0]=='o'
        mx=left//eff[g]
        if odd: mx=min(mx,len(GROUPS[g]))
        for n in range(mx+1): rec2(i+1,left-n*eff[g],cur+[n],q+n*qq)
    rec2(0,tot,[],0)
    return res
def w5(vid): return (INFO[vid][3],)+INFO[vid][4]
@lru_cache(None)
def grpmons(g,n):
    vs=GROUPS[g]; d={}
    it=itertools.combinations(vs,n) if vs[0][0]=='o' else itertools.combinations_with_replacement(vs,n)
    for t in it:
        wt=tuple(sum(w5(v)[i] for v in t) for i in range(5)) if t else (0,)*5
        wt=norm(wt)
        d.setdefault(wt,[]).append(tuple(v[1] for v in t))
    return d
def norm(wt): # SU4 weights mod (1,1,1,1)
    m=wt[4]; return (wt[0],wt[1]-m,wt[2]-m,wt[3]-m)
def addw(a,b): return tuple(x+y for x,y in zip(a,b))
def zero_mons(sec,target=(0,0,0,0)):
    parts=[(g,n) for g,n in zip(GR,sec) if n]
    half=[]; 
    parts.sort(key=lambda t:len(grpmons(*t)))
    cur={(0,0,0,0):[((),())]}
    def comb(cur,g,n):
        odd=GROUPS[g][0][0]=='o'; new={}
        for w1,l1 in cur.items():
            for w2,l2 in grpmons(g,n).items():
                w=addw(w1,w2); tgt=new.setdefault(w,[])
                for e,o in l1:
                    for t in l2: tgt.append((e,o+t) if odd else (e+t,o))
        return new
    k=len(parts)//2
    A=cur
    B=cur
    for i,(g,n) in enumerate(parts):
        if i%2: A=comb(A,g,n)
        else: B=comb(B,g,n)
    out=[]
    for w1,l1 in A.items():
        w2=tuple(t-a for t,a in zip(target,w1))
        for e1,o1 in l1:
            for e2,o2 in B.get(w2,()): out.append((tuple(sorted(e1+e2)),tuple(sorted(o1+o2))))
    return out
def count(W2,gh):
    S=sectors(W2,gh); tot=0;big=0
    for s in S:
        n=len(zero_mons(s)); tot+=n; big=max(big,n)
    return len(S),tot,big
if __name__=='__main__':
    for W in (4,8,12):
        for gh in (-2,-1,0,1): print(W/2,gh,count(W,gh),flush=True)
