"""Rebuild the SL(32,C) solution with the fewest families at rank three and check it exactly on the
whole Lorentz x Standard Model torus with separate code (dictionaries, not one-variable polynomials)."""
from math import comb
from collections import Counter
from flint import fmpz_mat
import lattice as L, key_lemma as K
n,cnt,r,g,ker,ms=L.minimal([(2,1,L.F16)],[1,3],seeds=(1,2),want=True)
sols=[v for v in ker if v[-1]]; M=fmpz_mat([v for v in ker]).lll()
v=min((list(map(int,M.row(i) if hasattr(M,'row') else [M[i,j] for j in range(M.ncols())])) for i in range(M.nrows())),key=lambda v:abs(v[-1]) or 1e9) if False else [[int(M[i,j]) for j in range(M.ncols())] for i in range(M.nrows())]
# combine to reach g
import itertools
best=None
for c in itertools.product(range(-3,4),repeat=len(v)):
    s=[sum(a*b[j] for a,b in zip(c,v)) for j in range(len(v[0]))]
    if s[-1]==g and (best is None or sum(map(abs,s))<sum(map(abs,best))): best=s
print('gcd',g); assert best
# full characters: weight = (a,b)+K weight
def full(V): return [(a,b)+z for dl,dr,S in V for z in S for a in range(-(dl-1),dl,2) for b in range(-(dr-1),dr,2)]
F16=K.F15+K.Z(1,1,0); V=[(2,1,F16)]; W=K.conj(V)
def lam(ws,j):
    E=[Counter() for _ in range(j+1)]; E[0][(0,)*6]=1
    for w in ws:
        for r in range(j,0,-1):
            for a,x in E[r-1].items(): E[r][tuple(p+q for p,q in zip(a,w))]+=x
    return E[j]
def cmul(P,Q):
    R=Counter()
    for a,x in P.items():
        for b,y in Q.items(): R[tuple(p+q for p,q in zip(a,b))]+=x*y
    return R
base=[full(V),[tuple(-x for x in w) for w in full(V)],full(W),[tuple(-x for x in w) for w in full(W)]]
D=Counter(); A=0
for c,m in zip(best,ms):
    if not c: continue
    P=Counter({(0,)*6:1}); a=0; dims=1
    for i,p in enumerate(m):
        for j in p: P=cmul(P,lam(base[i],j)); dims*=comb(32,j)
    for i,p in enumerate(m):
        for j in p: a+=(1,-1,1,-1)[i]*K.cub(32,j)*(dims//comb(32,j))
    A+=c*a; print(f'{c:6d} x', ' x '.join(f'L{j}({nm})' for nm,p in zip(('V','V*','W','W*'),m) for j in p))
    for w,x in P.items():
        for s,u in ((1,w),(-1,tuple(-y for y in w)),(1,(w[1],w[0])+w[2:]),(-1,(-w[1],-w[0])+tuple(-y for y in w[2:]))): D[u]+=0
    # M = P + conj P, conj swaps the Lorentz halves and inverts K; D = M - M*
    for w,x in P.items():
        cw=(w[1],w[0])+tuple(-y for y in w[2:])
        D[w]+=c*x; D[cw]+=c*x
        D[tuple(-y for y in w)]-=c*x; D[tuple(-y for y in cw)]-=c*x
T=Counter()
for z in K.F15:
    for sg,zz in ((1,z),(-1,tuple(-y for y in z))):
        for e in (1,-1): T[(e,0)+zz]+=sg; T[(0,e)+zz]-=sg
N=g
assert all(D[k]==N*T[k] for k in set(D)|set(T)); assert A==0
print('exact: clean, cubic index 0, families =',N)
