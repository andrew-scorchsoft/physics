"""Try two-extra-scalar D-term lift (eight-point) after open soft projection."""
from itertools import combinations,permutations
from collections import defaultdict
from sympy import Matrix
# hard θ_iA bits 8..27; Qbar integration vars 0..7; soft theta selected by two flavors bits28,29
def wedge(p,q):
    d=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if a&b or ((a|b)&(((1<<20)-1)<<8)).bit_count()>2:continue
            inv=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            d[a|b]+=(-1)**inv*x*y
    return {m:c for m,c in d.items() if c}
def add(*ps):
    d=defaultdict(int)
    for p in ps:
        for k,v in p.items():d[k]+=v
    return {m:c for m,c in d.items() if c}
def mul(*ps):
    d={0:1}
    for p in ps:d=wedge(d,p)
    return d
def scaled(p,k):return {m:k*v for m,v in p.items() if k*v}
def matches(L):
    if not L:yield [];return
    i=L[0]
    for j in L[1:]:
        for M in matches([k for k in L if k not in [i,j]]):yield [(i,j)]+M
def solve_fixture(tl,V,soft):
    def th(i,A):
        if i==5:return {1<<(28+soft.index(A)):1} if A in soft else {}
        return {1<<A:tl[i][0],1<<(4+A):tl[i][1],1<<(8+i*4+A):1}
    def W(i):
        return add(*[scaled(wedge(th(i,a),th(i,b)),v) for (a,b),v in V.items()])
    def B(i,j):
        return add(*[scaled(mul(*[th(k,a) for k,a in zip([i,i,j,j],p)]),(-1)**sum(p[a]>p[b] for a in range(4) for b in range(a+1,4))) for p in permutations(range(4))])
    bb={(i,j):B(i,j) for i in range(6) for j in range(i+1,6)};ww=[W(i) for i in range(6)]
    def pair(L):return add(*[mul(*[bb[i,j] for i,j in m]) for m in matches(L)])
    P5=add(*[wedge(ww[l],pair([i for i in range(5) if i!=l])) for l in range(5)])
    P6a=add(*[mul(ww[l],ww[m],pair([i for i in range(6) if i not in [l,m]])) for l,m in combinations(range(6),2)])
    P6b=pair(list(range(6)))
    # V^2 normalization this definition. Pfaffian twice or 8 etc is absorbed into b.
    vv=V.get((0,1),0)*V.get((2,3),0)-V.get((0,2),0)*V.get((1,3),0)+V.get((0,3),0)*V.get((1,2),0)
    S=3*V.get(tuple(soft),0) # 3/5 P5; multiply both sides by5
    msoft=(3<<28)|255
    ext=lambda p:{m^msoft:v for m,v in p.items() if m&msoft==msoft}
    X=ext(P6a);Y=ext(scaled(P6b,vv));R={m^255:v*S for m,v in P5.items() if m&255==255}
    keys=set(X)|set(Y)|set(R)
    return [[5*X.get(k,0),5*Y.get(k,0),R.get(k,0)] for k in keys]
rows=[]
for V,soft in [({(0,1):1},(0,1)),({(0,1):1},(2,3)),({(0,1):2,(2,3):3},(0,1)),({(0,1):2,(2,3):3},(0,2)),({(0,2):2,(1,3):1},(0,2))]:
    rows+=solve_fixture([(1,0),(0,1),(1,2),(2,1),(-1,1)],V,soft)
M=Matrix(rows);A=M[:,:2];b=M[:,2]
print('eight-point two-seed raw Qbar projection rank',A.rank(),'augmented',M.rank())
if A.rank()==M.rank(): print('coefficients',A.gauss_jordan_solve(b))
else: print('restricted two symmetric seed basis fails full one-soft coefficient equation')
assert A.rank()==M.rank()==2 and A.gauss_jordan_solve(b)[0]==Matrix([__import__('sympy').Rational(2,5),__import__('sympy').Rational(-1,20)])
for tl,V,soft in [ ([(2,1),(-1,2),(3,1),(5,-2),(3,-4)],{(0,1):1,(0,2):3,(1,3):-2,(2,3):4},(1,3)), ([(1,2),(3,5),(2,-1),(-1,4),(1,1)],{(0,3):7,(1,2):-2,(0,1):4},(2,3)) ]:
    hold=solve_fixture(tl,V,soft)
    assert all(8*x-y==20*z for x,y,z in hold)
    print('held-out exact all-component rows',len(hold),'pass')
# Complete finite interpolation in hard dotted-spinor variables on a dense GL2 chart.
# Every residual hard coefficient is separately homogeneous of degree 0,1,or 2 in
# each spinor (two initial theta per leg minus residual theta). Thus after fixing
# first two independent spinors to the basis, taking (1,t) for each of the other
# three gives degree <=2 in each t. The 3^3 exact grid verifies polynomial identity.
# Generic nondegenerate V is SL4-equivalent up to scale to v01=v23=1 (Darboux).
# Homogeneity extends by polynomial continuity to degenerate V. Check all six
# soft flavours to avoid any reliance on spanning arguments for soft polarizations.
from itertools import product
row_count=0
for t1,t2,t3 in product(range(3),repeat=3):
    for soft in combinations(range(4),2):
        hold=solve_fixture([(1,0),(0,1),(1,t1),(1,t2),(1,t3)],{(0,1):1,(2,3):1},soft)
        assert all(8*x-y==20*z for x,y,z in hold),(t1,t2,t3,soft)
        row_count+=len(hold)
print('complete 3^3 interpolation grid, all six soft flavours, canonical generic V: exact rows',row_count)
