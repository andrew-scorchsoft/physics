"""More twisted ko groups with ext_a1.py: known check Spin-Z4 (Omega_5=Z16, Omega_6=0), plain Spin x Q8, and the D4 case."""
from ext_a1 import *
import ext_a1
N=17
e=lambda *t:{tuple(t)}
show("Spin x_Z2 Z4 : BZ2, w2=a^2 (check: 4:Z, 5:Z16, 6:0)",build([1],[e(2)],[set()],set(),e(2),N),N)
def quotient(M_build,degs,kill,N,ideal_deg):
    pass
def build_rel(degs,s1,s2,w1,w2,N,zero):
    """same as build, but drop monomials for which zero(m) (monomial ideal closed under Sq)"""
    n=len(degs);mons={d:[] for d in range(N+3)}
    def rec(i,rem,cur):
        if i==n:
            if not zero(cur): mons[N+2-rem].append(tuple(cur))
            return
        for k in range(rem//degs[i]+1): rec(i+1,rem-k*degs[i],cur+[k])
    rec(0,N+2,[])
    one=tuple([0]*n);cache={}
    red=lambda p:{m for m in p if not zero(m)}
    def sq(m):
        if m==one:return set(),set()
        if m in cache:return cache[m]
        i=next(k for k in range(n) if m[k]);g=tuple(int(k==i) for k in range(n));r=tuple(a-b for a,b in zip(m,g))
        b1,b2=sq(r)
        o=red(pmul(s1[i],{r})^pmul({g},b1)),red(pmul(s2[i],{r})^pmul(s1[i],b1)^pmul({g},b2))
        cache[m]=o;return o
    idx={d:{m:i for i,m in enumerate(mons[d])} for d in mons}
    vec=lambda d,p:sum(1<<idx[d][m] for m in red(p))
    S1,S2=[],[]
    for d in range(N+1):
        l1,l2=[],[]
        for m in mons[d]:
            a,b=sq(m);l1.append(vec(d+1,a^pmul(w1,{m})));l2.append(vec(d+2,b^pmul(w1,a)^pmul(w2,{m})))
        S1.append(l1);S2.append(l2)
    return Mod([len(mons[d]) for d in range(N+1)],S1,S2)
# D4 (order 8): F2[x,y,w]/(xy), Sq1 w=(x+y)w, Sq2 w=w^2
D=([1,1,2],[e(2,0,0),e(0,2,0),{(1,0,1),(0,1,1)}],[set(),set(),e(0,0,2)])
z=lambda m:m[0]>0 and m[1]>0
show("D4 bundles, w2=x^2+y^2 (model n_V=6)",build_rel(*D,set(),{(2,0,0),(0,2,0)},N,z),N)
# Q8: 1; x,y->x2,y2 ; z3 ; times e4 (Sq1 e=Sq2 e=0). Built by hand.
def q8():
    dim=[];S1=[];S2=[]
    for d in range(N+3): dim.append({0:1,1:2,2:2,3:1}[d%4])
    for d in range(N+1):
        S1.append([1,2] if d%4==1 else [0]*dim[d]); S2.append([0]*dim[d])
    return Mod(dim[:N+1],S1,S2)
show("Spin x Q8 (untwisted; includes a point)",q8(),N)
# Z2 x Z4 bundles (a; x,y), x^2=0, w2=a^2+ax : V4 bundles with b^2=0 (type II rank 8 model)
D=([1,1,2],[e(2,0,0),set(),set()],[set(),set(),e(0,0,2)])
show("Z2xZ4, w2=a^2+ab, b^2=0 (model n_V=8)",build_rel(*D,set(),{(2,0,0),(1,1,0)},N,lambda m:m[1]>1),N)
# Z4 x Z4 , w2=ab, a^2=b^2=0
D=([1,1,2,2],[set()]*4,[set(),set(),e(0,0,2,0),e(0,0,0,2)])
show("Z4xZ4, w2=ab, a^2=b^2=0",build_rel(*D,set(),{(1,1,0,0)},N,lambda m:m[0]>1 or m[1]>1),N)
