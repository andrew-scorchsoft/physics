"""D533 independent tensor/exterior/phase first-jet fixture, stdlib.
Optional --compare-d502 verifies exact scalar multiples against the live engine
(python-flint needed only in that mode).
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import sys
from pathlib import Path

fields=['w0','w1','b0','b1']+[f'x{A}{B}' for A,B in combinations(range(4),2)]
fields += [f'{k}{A}' for k in ('m','n') for A in range(4)]
fields += [f'l{a}{A}' for a in range(2) for A in range(4)]
def star(v): return v[0]+'s'+v[1:]
pairs={v:star(v) for v in fields}
pairs.update(c='cs',bc='bcs',B='Bs')
odd={v for v in fields if v.startswith(('m','n','l'))}|{'c','bc'}
odd|={pairs[v] for v in pairs if v not in odd}
names=tuple(pairs)+tuple(pairs.values())
assert len(names)==len(set(names))
def mon(vs):
    ov=[v for v in vs if v in odd]
    if len(set(ov))!=len(ov): return None,0
    sig=(-1)**sum(v>w for i,v in enumerate(ov) for w in ov[i+1:])
    return tuple(sorted(vs)),sig
def poly(terms):
    r=defaultdict(Fraction)
    for vs,val in terms:
        k,z=mon(vs)
        if z:r[k]+=z*val
    return {k:v for k,v in r.items() if v}
def diff(P,v):
    terms=[]
    for k,c in P.items():
        for i,w in enumerate(k):
            if w==v:
                ss=(-1)**sum(t in odd for t in k[:i]) if v in odd else 1
                terms.append((k[:i]+k[i+1:],ss*c))
    return poly(terms)
def summ(*Ps): return poly((k,c) for P in Ps for k,c in P.items())
def times(P,c): return poly((k,c*w) for k,w in P.items())
def epsilon(*v):
    if len(set(v))<len(v):return 0
    return (-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
K=[]
K.append(poly([( ('c','ws1','bs0'),1),(('c','ws0','bs1'),-1)]))
K.append(poly((('c',f'x{A}{B}',f'ls0{D}',f'ls1{E}'),z)
    for A,B in combinations(range(4),2)
    for D,E,z in ((B,A,1),(A,B,-1))))
K.append(poly((('c',f'x{A}{B}',f'ms{D}',f'ns{E}'),-epsilon(A,B,D,E))
    for A,B in combinations(range(4),2) for D in range(4) for E in range(4)))
K.append(poly((('c',f'b{a}',f'ns{A}',f'ls{a}{A}'),1)
    for a in range(2) for A in range(4)))
K.append(poly((('c',f'w{a}',f'ms{A}',f'ls{a}{A}'),1)
    for a in range(2) for A in range(4)))
assert [len(P) for P in K]==[2,12,12,8,8]
assert all(not (set(P)&set(Q)) for i,P in enumerate(K) for Q in K[i+1:])
for P in K:
    for Q in K: assert not poly((k+kk,v*vv) for k,v in P.items() for kk,vv in Q.items())
# Even infinitesimal group action, independent Leibniz replacement.
def act(P,R):
    return poly((k[:i]+(u,)+k[i+1:],val*z)
        for k,val in P.items() for i,v in enumerate(k)
        for u,z in R.get(v,[]))
R=[]
for a,b in [(0,1),(1,0)]:
    E={f'w{b}':[(f'w{a}',1)],f'b{b}':[(f'b{a}',1)],
       f'ws{a}':[(f'ws{b}',-1)],f'bs{a}':[(f'bs{b}',-1)]}
    for A in range(4):E[f'ls{a}{A}']=[(f'ls{b}{A}',-1)]
    R.append(E)
for i in range(3):
    for a,b in [(i,i+1),(i+1,i)]:
        E={f'ls{j}{b}':[(f'ls{j}{a}',1)] for j in range(2)}
        E.update({f'{v}{a}':[(f'{v}{b}',-1)] for v in ('ms','ns')})
        for A,B in combinations(range(4),2):
            if a not in (A,B): continue
            C,D=(b if A==a else A,b if B==a else B)
            if C!=D:E[f'x{A}{B}']=[(f'x{min(C,D)}{max(C,D)}',-epsilon(C,D))]
        R.append(E)
for P in K:
    for E in R: assert not act(P,E)
    # Delta is zero term-by-term, stronger than cancellation.
    for f,fs in pairs.items(): assert not diff(diff(P,fs),f)
# All fermionic-physical antifields set zero on Ψ_i=barc Im w_i.
Z={pairs[v] for v in fields if v in odd}
def restrict(P): return {k:v for k,v in P.items() if not set(k)&Z}
for P in K[1:]:
    assert not restrict(P)
    for v in names: assert not restrict(diff(P,v))
# W/B pair term survives this partial graph; on full graph its value zero
# by barc^2 while its field jet may be nonzero (D532), not accidentally zero.
assert restrict(K[0])==K[0]
assert restrict(diff(K[0],'ws0'))
# Independent leading normalized phase-patch derivative ratios.
# No new integration needed for generators with identically zero jet.
from math import gamma,sqrt,pi
r=[2*gamma((j+2)/2)/gamma((j+3)/2) for j in (0,2,4)]
assert all(abs(x-y)<1e-14 for x,y in zip(r,[4/sqrt(pi),8/(3*sqrt(pi)),32/(15*sqrt(pi))]))
if '--compare-d502' in sys.argv:
    if len(sys.argv)>2: engine=Path(sys.argv[-1])
    else: engine=Path(__file__).resolve().parents[1]/'d502'/'blind'
    sys.path.insert(0,str(engine))
    import coh as C
    basis=[]
    for sec,P in C.invariants(12,-1):
        desc=' '.join(f'{a}^{b}' for a,b in zip(C.GR,sec) if b)
        if any(C.EV[i][0]=='y' for m in P for i in m[0]) or 'cs' in desc or 'c^1' not in desc.split():continue
        basis.append(poly((tuple(C.EV[i] for i in ev)+tuple(C.OD[i] for i in od),v) for (ev,od),v in P.items()))
    assert len(basis)==5
    for P in K:
        matched=[Q for Q in basis if Q.keys()==P.keys()]
        assert len(matched)==1
        Q=matched[0];v=next(iter(P));l=Q[v]/P[v]
        assert all(Q[v]==l*P[v] for v in P)
    print("Actual D502 five tensor polynomials: exact scalar multiples")
print("PASS D533 five tensors, 40 raising/lowering checks, all Δ and restricted first jets")
