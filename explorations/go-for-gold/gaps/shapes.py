"""The 42 Conway classes that fix at least four directions (Persson-Volpato 1504.07260, tables 1-3), as Frame shapes.
k along the circle-momentum direction and failing fraction, from eigenvalue orders alone. Exact, no random walk."""
from math import gcd, lcm
from fractions import Fraction as F
T="""1:24|1:8 2:8|1:6 3:6|1:4 2:2 4:4|1:4 5:4|1:2 2:2 3:2 6:2|1:3 7:3|1:2 2:1 4:1 8:2|1:2 11:2|1:1 2:1 7:1 14:1|1:1 3:1 5:1 15:1
2:12|3:8|4:6|2:4 4:4|6:4|2:2 10:2|2:1 4:1 6:1 12:1|2:3 6:3|4:2 8:2|1:8 2:-8 4:8|1:4 2:-2 4:-2 8:4|2:4 4:-4 8:4|1:3 3:-2 9:3|1:2 2:-2 3:2 4:2 6:-2 12:2
1:4 2:1 3:-4 6:5|1:5 2:-4 3:1 6:4|1:2 2:1 5:-2 10:3|1:3 2:-2 5:1 10:2|1:1 2:2 3:1 4:-2 12:2|1:2 3:-2 4:1 6:2 12:1
1:-8 2:16|1:-3 3:9|1:-4 2:6 4:4|2:-4 4:8|1:-1 5:5|1:-4 2:5 3:4 6:1|1:-2 2:4 3:-2 6:4|1:-1 2:-1 3:3 6:3|1:-2 2:3 4:1 8:2|1:-2 2:3 5:2 10:1|1:-2 2:2 3:2 4:1 12:1"""
def parse(s): return {int(x.split(':')[0]):int(x.split(':')[1]) for x in s.split()}
shapes=[parse(s) for l in T.splitlines() for s in l.split('|')]
name=lambda m:'.'.join(f'{a}^{c}' if c!=1 else str(a) for a,c in sorted(m.items()))
def info(m):
    assert sum(a*c for a,c in m.items())==24
    N=1
    for a in m:N=lcm(N,a)
    e={d:sum(c for a,c in m.items() if a%d==0) for d in range(1,N+1) if N%d==0}   # multiplicity of primitive d-th roots
    assert all(v>=0 for v in e.values())
    E=F(-1,24)*sum(F(c,a) for a,c in m.items())      # left energy of the g-twisted sector
    x=(-E*N)%1; lam=x.denominator if x else 1
    O={d for d,v in e.items() if v>0}
    dstar=max(d for d in e if all(t in O for t in e if d%t==0))
    ph=sum(1 for r in range(N) if N//gcd(N,r) in O)
    return dict(N=N,lam=lam,fix=e[1],E=E,O=sorted(O),kKK=N//dstar,fail=F(N-ph,N))
if __name__=='__main__':
    assert len(shapes)==42 and len({name(m) for m in shapes})==42
    print(f"{'shape':34} N lam fix E_twist  orders of eigenvalues -> k(KK), failing fraction")
    for m in shapes:
        i=info(m);assert i['fix']>=4
        print(f"{name(m):34}{i['N']:3}{i['lam']:3}{i['fix']:4} {str(i['E']):7} {i['O']} -> {i['kKK']}, {i['fail']}")
