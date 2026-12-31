"""Spin(10) character test in CENTRE and annulus profile checks in COMPARISONS."""
from collections import Counter
from itertools import combinations, product, permutations
import mpmath as mp

signs = [s for s in product((1,-1),repeat=5) if s.count(-1)%2 == 0]
rho = (8,6,4,2,0)
weights = [(0,)*5, (2,0,0,0,0), (1,)*5, (1,1,1,1,-1)]
def alternating_orbit():
    for p in permutations(range(5)):
        parity = sum(x>y for x,y in combinations(p,2))
        for s in signs:
            yield (-1)**parity, tuple(rho[i]-s[i]*rho[j] for i,j in enumerate(p))

orbit = list(alternating_orbit())
for n in range(1,9):
    c = Counter(tuple(map(sum,zip(*v))) for v in combinations(signs,n))
    mult = [sum(det*c[tuple(x+y for x,y in zip(lam,w))] for det,w in orbit)
            for lam in weights]
    assert mult == [0,0,int(n==1),0]
print('Caps on the pure Dirichlet boundary passed.')

# Beta decays exponentially. Integrate in x=pi^2 |r| to avoid overflow.
for digits in [40,65]:
    mp.mp.dps = digits
    def functions(x):
        em = mp.exp(-x)
        beta = mp.log1p(em)-mp.log(-mp.expm1(-x))
        h = -x-mp.log(-mp.expm1(-2*x))
        return beta,h
    for n in (0,1):
        def f(x):
            b,h = functions(x)
            return b*h**n
        val = 2*mp.quad(f,[0,1,10,mp.inf])/mp.pi**2
        assert abs(val - (1-n)*mp.mpf('.5')) < mp.mpf(10)**(6-digits)
print('Two annulus endpoint profiles passed.')
