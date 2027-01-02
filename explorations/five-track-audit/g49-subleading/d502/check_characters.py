"""Independent (characteristic-zero) count of SU(2)xSU(4) invariants by Weyl alternation, no linear algebra."""
from enum_bv import *
from collections import Counter
def char(content):
    cur=Counter({(0,0,0,0):1})
    for s,k in content:
        h=Counter(t for _,t in sub(s,k)); nx=Counter()
        for a,x in cur.items():
            for b,y in h.items(): nx[tuple(map(int.__add__,a,b))]+=x*y
        cur=nx
    return cur
rho=(3,2,1,0)
def ninv(content):
    ch=char(content); n=0
    for p in itertools.permutations(range(4)):
        v=[rho[i]-rho[p[i]] for i in range(4)]; s=perm_sign(p)
        w=(v[0]-v[3],v[1]-v[3],v[2]-v[3])
        n+=s*(ch[(0,)+w]-ch[(2,)+w])
    return n
want={(12,-2):16,(12,-1):92,(12,0):281,(12,1):525,(8,-1):11,(8,0):39}
for (w,gh),v in want.items():
    n=sum(ninv(c) for c in contents(w,gh)); print(w,gh,n); assert n==v
