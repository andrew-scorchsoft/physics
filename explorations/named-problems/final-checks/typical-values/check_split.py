"""Exact finite checks of (G5). Run with python3 check_split.py."""
from fractions import Fraction as F
from itertools import product

# Null coordinates (t+x,t-x), other two spatial coordinates zero.
def before(a,b):
    return a[0] < b[0] and a[1] < b[1]

def s(a,b):
    return (b[0]-a[0])*(b[1]-a[1])

def along(a,b,t):
    return tuple(x+t*(y-x) for x,y in zip(a,b))

def reflect(a):
    return (-a[1],-a[0])

# S=40^3, R=4. Two nearly null turns make the long outer legs traversable.
l=(-32000,)*2
r=reflect(l)
y=(-80,)*2
z=(F('79.99'),F('-79.99'))
w=reflect(y)
p=(F('-80.01'),)*2
d=(p[0]-F(1,20000), l[1]+F(1,20000))
extra=(F('-79.5'),F('-80.005'))
assert before(p,extra) and before(extra,z) and not (before(extra,y) or before(y,extra))
assert s(p,z)<16 and 1<s(y,z)<2 and 1<s(z,w)<2 and s(y,w)>9*16

def check(k,ratio,left,right,cutoff=16,central=True):
    u=(-32001,)*2 if left else l
    v=(32001,)*2 if right else r
    path=[u]+[l]*left+[d,p,y,z,w,reflect(p),reflect(d)]+[r]*right+[v]
    cloud=set(path)|{extra,reflect(extra)}
    for a,b in zip(path,path[1:]):
        assert before(a,b) and s(a,b)<16
        for i in range(1,k+1):
            t=F(1,3)+F(i,3*(k+1))
            if not central and z in (a,b):
                t=F(i,1000*(k+1)) if a==z else 1-F(i,1000*(k+1))
            cloud.add(along(a,b,t))
    for a,b in [(y,z),(z,w)]+[(u,l)]*left+[(r,v)]*right:
        inside=[c for c in cloud if before(a,c) and before(c,b)]
        assert len(inside)==k
        if central:
            assert all(before(along(a,b,F(1,3)),c) and before(c,along(a,b,F(2,3))) for c in inside)
    pts=sorted(cloud)
    bit={a:1<<i for i,a in enumerate(pts)}
    edges={b:[] for b in pts}
    for b in pts:
        for a in pts:
            if before(a,b) and (cutoff is None or s(a,b)<cutoff):
                edges[b].append((a,sum(bit[c] for c in pts if before(a,c) and before(c,b))))
    U=[F(2,3)*ratio**(n-k) if n>=k else F(0) for n in range(len(pts))]

    def diff(start,end,marks,no_visit=(),no_count=()):
        # Direct recursion over incoming edges, evaluated for each toggle assignment.
        ans=0
        for absent in product((0,1),repeat=len(marks)):
            vertices=set(pts)-{a for a,off in zip(marks,absent) if off}
            mask=sum(bit[a] for a in vertices-set(no_count))
            val={start:1}
            for b in pts:
                if b in vertices and b not in no_visit and before(start,b) and (b==end or before(b,end)):
                    val[b]=sum(val[a]*U[(mask & mid).bit_count()] for a,mid in edges[b] if a in val)
            ans+=(-1)**sum(absent)*val[end]
        return ans

    lm=[l]*left+[y]
    rm=[w]+[r]*right
    lhs=diff(u,v,lm+[z]+rm)
    L,R=diff(u,z,lm),diff(z,v,rm)
    if central and cutoff:
        assert lhs==L*R!=0
        # Forbid y or w as vertices while retaining their effects on counts.
        assert diff(u,z,lm,[y]) and diff(z,v,rm,[w])
        assert diff(u,z,lm,no_count=[extra])!=L
        assert diff(z,v,rm,no_count=[reflect(extra)])!=R
    return lhs-L*R

if __name__=='__main__':
    cases=list(product(range(3),[F(1,3),F(-1,2)],(0,1),(0,1)))
    for case in cases:
        check(*case)
    print(len(cases),'exact nonzero identities, both bypass and incomparable-count checks passed')
    for options in [dict(cutoff=None),dict(central=False)]:
        error=check(1,F(-1,2),1,1,**options)
        print(options,'LHS minus RHS =',error)
        assert error
