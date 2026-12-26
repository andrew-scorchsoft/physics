"""Own enumeration: all V with n<=11 (hypercharge ignored), any Lorentz content.  Unknown
integers (or rationals) g,a,b,d for V, L2, S2, VxVbar; solve D = 3F and the cubic condition."""
from weights import *
from fractions import Fraction as Q
import sys
NM=int(sys.argv[1]) if len(sys.argv)>1 else 11
c3=K(3,1,0); c3b=dual(c3); o=one
def sub(a,b): return add(a,scale(b,-1))
COL={'1':o,'3':c3,'3b':c3b,'8':sub(mul(c3,c3b),o),'6':S2(c3),'6b':S2(c3b)}
c10=sub(mul(COL['6'],c3),COL['8']); COL['10']=c10; COL['10b']=dual(c10)
def wk(d): return Counter({(0,0,0,0,m,0):1 for m in range(-d+1,d,2)})
types=[]
for cn,c in COL.items():
  for w in range(1,NM+1):
    for j in range(1,NM+1):
      for k in range(1,NM+1):
        d=dim(c)*w*j*k
        if d<=NM and (cn,w,j,k)!=('1',1,1,1): types.append((d,cn,w,j,k,lor(j-1,k-1,mul(c,wk(w)))))
types.sort(key=lambda t:t[0])
def flat(c):
    r=Counter()
    for k,v in c.items(): r[k[:5]+(0,)]+=v
    return r
T=scale(flat(F),3)
def solve(rows,nv):
    rows=[r for r in rows if any(r)]; r=0; piv=[]
    for c in range(nv):
        i=next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if i is None: continue
        rows[r],rows[i]=rows[i],rows[r]; p=rows[r][c]; rows[r]=[x/p for x in rows[r]]
        for j in range(len(rows)):
            if j!=r and rows[j][c]:
                f=rows[j][c]; rows[j]=[x-f*y for x,y in zip(rows[j],rows[r])]
        piv.append(c); r+=1
    if any(x[nv] for x in rows[r:]): return None
    return piv,rows[:r]
def rec(i,left):
    yield []
    for t in range(i,len(types)):
        if types[t][0]>left: break
        for r in rec(t,left-types[t][0]): yield [t]+r
seen=0; ok=0
for s in rec(0,NM):
    tt=[types[t] for t in s]
    if not(any(t[1]!='1' for t in tt) and any(t[2]>1 for t in tt) and any(t[3]*t[4]>1 for t in tt)): continue
    u=sum(t[0] for t in tt)
    for sing in range(NM-u+1):
        seen+=1; V=add(*[t[5] for t in tt],scale(one,sing)); n=dim(V)
        H=mul(V,bar(V)); hd=add(H,scale(dual(H),-1))
        D=[unpaired(V),unpaired(L2(V)),unpaired(S2(V)),hd]
        keys=set().union(*D,T); R={tuple(Q(d.get(k,0)) for d in D)+(Q(T.get(k,0)),) for k in keys}
        R.add((Q(1),Q(n-4),Q(n+4),Q(n),Q(0)))
        r=solve([list(x) for x in R],4)
        if r:
            ok+=1; print("n",n,[(t[1],t[2],t[3],t[4]) for t in tt],"singlets",sing,"(V,L2,S2,VVbar) rows",[[str(x) for x in q] for q in r[1]])
print("shapes",seen,"survive without hypercharge",ok)
