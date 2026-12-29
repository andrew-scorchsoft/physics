"""Independent P48 check via characters, Fourier coefficients and event intersections."""
from ast import literal_eval
from fractions import Fraction as F
from itertools import combinations, product
from math import log2, pi, sin, isqrt
from pathlib import Path

rows = Path(__file__).with_name("test_access.txt").read_text().splitlines()
assert rows[-1] == "FAILURES 0"
for m in range(1, 7):
    # Nonzero characters have equal numbers of + and - signs.
    assert list(map(int, rows[m].split())) == [m, 2**m, 2**m, 2**(m-1), 2**(m-1), 0]
print("Characters and full mask counts verified")
checked = set()
worst = 0.
for row in rows:
    fields = row.split()
    if len(fields) != 9 or fields[2] not in ("1", "3/2", "7/5"):
        continue
    n, b = map(int, fields[:2])
    a = F(fields[2])
    x = pi * float(a-1)/8
    t = min(1., b/64)
    miss = t if not x else t*(sin(b*x)/(b*sin(x)))**2
    expected = t/b, miss, 1-miss, miss, miss**2, 2*miss*(1-miss)
    worst = max(worst, *(abs(u-float(v)) for u,v in zip(expected,fields[3:])))
    checked.add((n,b,a))
    if b == 64 and a == F(7,5):
        assert 1-miss > .98
    if b == 64 and a == 1:
        assert miss == 1
sizes = (16, 64, 256, 1024)
assert checked == {(n,b,a) for n,b,a in product(
    sizes, (1,4,16,64), (1,F(3,2),F(7,5))) if b <= n}
assert worst < 1e-10
print(len(checked), "Fourier and independent/copy checks, error below 1e-10")
for n in sizes:
    # In the shift graph only two alternating words give duplicate non-loop
    # orientations, the constant words give loops. Hence 2n-3 edges.
    for kind, edges, d in [('cycle',2*n,n//4), ('torus',2*n,isqrt(n)),
                            ('shift',2*n-3,int(log2(n))), ('twin',2*n-5,int(log2(n)))]:
        # Each step can add at most one 1. Appending bits attains the bound.
        expected = n,kind,edges,d,n-1,n-1,2*d,d,d+1
        assert " ".join(map(str,expected)) in rows
print("16 graph rows including both launch delays verified")

# Independently minimise the adjacency list one vertex at a time.
required = {(0,1),(0,2),(1,3),(1,4),(5,6),(5,7),(6,8),(6,9),(2,9),(4,7)}
forbidden = {(0,3),(1,2),(5,8),(6,7)}
def fill(u,edges):
    if u == 10:
        return edges  # the mandatory edges alone ensure connectivity
    free = [v for v in range(u+1,10) if (u,v) not in edges | forbidden]
    k = 4-sum(u in pair for pair in edges)
    if k >= 0:
        for more in combinations(free,k):
            answer = fill(u+1, edges | {(u,v) for v in more})
            if answer:
                return answer
target = fill(0, required)
pos = rows.index("Conditional column on lexicographically first admissible target")
assert sorted(target) == literal_eval(rows[pos+1])
totals = [F(0)]*4
for mask in range(4):
    g = target.copy()
    for i in (0,1):
        if mask >> i & 1:
            g ^= {(5*i+u,5*i+v) for u,v in product((0,1),(2,3))}
    def hood(v):
        return {v} | {j for edge in g if v in edge for j in edge}
    def intersection(subset, split):
        a = set().union(*(hood(5*i) for i in subset))
        b = set().union(*(hood(5*i+4) for i in subset))
        return F(1, 2**(len(a)+len(b) if split else len(a|b)))
    def exact(split):
        # Möbius inversion of both upper sets of enabling events.
        return sum((-1)**((m^mask).bit_count())*
                   intersection([i for i in range(2) if m>>i & 1],split)
                   for m in range(4) if mask | m == m)
    u = mask.bit_count()
    law = [exact(False),exact(True),F(1023**(2-u),1024**2),F(mask==0)]
    assert list(map(F,rows[pos+3+mask].split()[1:])) == law
    totals = [x+y for x,y in zip(totals,law)]
assert totals == list(map(F, rows[pos+7].split()[1:]))
print("Reverse column totals", *totals)
print("PASS")
