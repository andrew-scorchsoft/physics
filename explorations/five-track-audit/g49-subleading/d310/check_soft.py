from itertools import permutations, combinations
from collections import defaultdict
from math import comb

def multiply(x, y):
    z = defaultdict(int)
    for a,u in x.items():
        for b,v in y.items():
            if a & b: continue
            n = sum((b & ((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i & 1)
            z[a|b] += (-1)**n*u*v
    return dict(z)

# tildeλ1,3 selects coordinates 0..3; tildeλ2,4 selects 4..7
off = [0,4,0,4]
def B(i,j):
    z=defaultdict(int)
    for p in permutations(range(4)):
        sign=(-1)**sum(p[s]>p[t] for s in range(4) for t in range(s+1,4))
        term={0:sign}
        for t in range(4):
            term=multiply(term,{1<<(off[i if t<2 else j]+p[t]):1})
        for k,v in term.items(): z[k]+=v
    return z

values=[multiply(B(i,j), B(k,l)).get(255,0)
        for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]]
assert values == [96,576,96]
qbar=sum(values)
for a in range(4):
    for b in range(4):
        eta={sum(255<<(8+8*j) for j in s):1
             for s in combinations(range(a+b), b)}
        # bit 0..7 represents the δQ photon component θ1⁴θ2⁴
        out=multiply({255:qbar},eta)
        assert len(out)==comb(a+b,b)
        assert set(out.values())=={768}
        print(a,b,len(out),768)
