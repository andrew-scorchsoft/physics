"""Finite checks of Section 4. Run python check_switches.py with Python 3.

Two separated triples, plus unselected competitors and central points.
Compute the truncated field by forward substitution and separately by
enumerating chains. Geometry and weights are rational. No Poisson sampling.
"""
from fractions import Fraction as Q
from itertools import product

h = 30
T = h**3
t = T // 2 - h
R, r = t - Q(3, 4*t), h - Q(3, 4*h)
O, X = (0,0,0,0), (T,0,0,0)
limit = Q(h*h,100)

def square(a,b):
    return (b[0]-a[0])**2 - sum((v-u)**2 for u,v in zip(a[1:],b[1:]))

def before(a,b):
    return a[0] < b[0] and square(a,b) > 0

def test(k, strength):
    fixed = [O,X]
    triples = []
    for i in range(2):
        u,v = (R,0) if i == 0 else (0,R)
        triple = [(t,u,v,0), (T//2,u,v,r), (T-t,u,v,0)]
        triples.append(triple)
        # Alternative, unselected points at the same three times.
        for time,x,y,z in triple:
            fixed.append((time,x,y,z+Q(1,10000)))
        for a,b in zip([O]+triple, triple+[X]):
            assert 1 <= square(a,b) <= 2
            for j in range(1,k+1):
                f = Q(1,3)+Q(j,3*(k+1))
                fixed.append(tuple(x+f*(y-x) for x,y in zip(a,b)))
    marks = triples[0]+triples[1]
    assert all(square(a,b) < -100*h*h for a,b in product(*triples))
    points = sorted(fixed+marks)
    for triple in triples:
        for a,b in zip([O]+triple, triple+[X]):
            assert sum(before(a,p) and before(p,b) for p in points) == k
    edges = {(a,b): {p for p in points if before(a,p) and before(p,b)}
             for a in points for b in points if before(a,b) and square(a,b)<limit}
    def weight(n):
        return 0 if n<k else Q(-1,2)**n
    def field(mask):
        present = set(fixed) | {p for j,p in enumerate(marks) if mask >> j & 1}
        amp = {O: strength}
        children = {p: [] for p in present}
        for b in points[1:]:
            if b not in present:
                continue
            amp[b] = 0
            for a in children:
                if (a,b) in edges:
                    w = weight(len(edges[a,b] & present))
                    amp[b] += amp[a]*w
                    children[a].append((b,w))
        def paths(a):
            if a == X:
                return 1
            return sum(w*paths(b) for b,w in children[a])
        assert strength*paths(O) == amp[X]
        return amp[X]
    f = [field(mask) for mask in range(64)]
    for i,j in product(range(8),repeat=2):
        assert f[i+8*j] == f[i]+f[8*j]-f[0]
    for stride in (1,8):
        mixed = sum((-1)**(3-bin(i).count('1'))*f[i*stride] for i in range(8))
        assert mixed == strength*weight(k)**4
    print(f"k={k}, source={strength}, 64 states, mixed difference {mixed}")

for k in range(4):
    for strength in (1,Q(-3,7)):
        test(k,strength)
