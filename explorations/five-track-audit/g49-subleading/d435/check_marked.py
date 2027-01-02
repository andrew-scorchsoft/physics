"""Formal exact weights and exterior algebra of the trace Gaussian."""
from itertools import combinations
splus = (1, -1, 0)
sminus = tuple(-v for v in splus)
internal = [(1,1,0), (-1,-1,0), (1,1,-2), (-1,-1,2)]
w = []
for spin, s in zip(('+','-'), (splus,sminus)):
    for a,v in enumerate(internal,1):
        d = tuple(i+j for i,j in zip(s,v))
        assert all(x%2 == 0 for x in d)
        w.append((spin,a,tuple(x//2 for x in d)))
assert [i[2] for i in w[:4]] == [(1,0,0),(0,-1,0),(1,0,-1),(0,-1,1)]
assert [i[2] for i in w[4:]] == [(0,1,0),(-1,0,0),(0,1,-1),(-1,0,1)]
for dims, expected in [(3,4),(2,8)]:
    pairs = []
    for (i,a,x),(j,b,y) in combinations(w,2):
        if all(u+v == 0 for u,v in zip(x[:dims],y[:dims])):
            assert i != j
            pairs.append((i,a,j,b))
    assert len(pairs) == expected
    if dims == 3:
        perm = [b for i,a,j,b in pairs]
        assert perm == [2,1,4,3]
        assert sum(a>b for a,b in combinations(perm,2))%2 == 0
assert (-1)**(4*3//2) == 1

def mul(f,g):
    out={}
    for a,x in f.items():
        for b,y in g.items():
            if a&b: continue
            s=sum(i>j for i in range(8) if a>>i&1 for j in range(8) if b>>j&1)
            out[a|b]=out.get(a|b,0)+(-1)**s*x*y
    return out
E={0:1}
for i,(j,v) in enumerate(zip([1,0,3,2],[2,3,5,7])):
    E=mul(E,{0:1,(1<<i)|(1<<(4+j)):-v})
assert E[255]==210
assert mul(E,{15:1}).get(255,0)==0
assert mul(E,{240:1}).get(255,0)==0
assert mul(E,{255:1})[255]==1
print('PASS generic and m=0 opposite-spin pairing, Pfaffian parity, one and two extremal waves')
