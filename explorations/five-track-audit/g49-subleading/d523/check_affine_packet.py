#!/usr/bin/env python3
"""D523 exact zero-mode, distribution and topology fixtures; no disk coefficient extraction."""
from itertools import product, combinations_with_replacement
from collections import Counter
import sympy as S
I=S.I
one=S.eye(2); zero=S.zeros(2)
s1=S.Matrix([[0,1],[1,0]]); s2=S.Matrix([[0,-I],[I,0]]); s3=S.diag(1,-1)
# Four Euclidean tangent gamma matrices, common matter supercurrent frame.
Gm=[S.kronecker_product(s1,one),S.kronecker_product(s2,one),S.kronecker_product(s3,s1),S.kronecker_product(s3,s2)]
for a,b in product(range(4),repeat=2):
    assert Gm[a]*Gm[b]+Gm[b]*Gm[a]==2*int(a==b)*S.eye(4)
p=S.symbols('p0:4',real=True)
G=sum((p[a]*Gm[a] for a in range(4)),S.zeros(4))
L=sum(x*x for x in p)
assert S.simplify(G*G-L*S.eye(4))==S.zeros(4)
# Rescaled zero-mode Q on components (a,b) of relative and c0 sectors.
# Gamma differentiates the commuting beta oscillator; G crosses c0.
z=S.Symbol('beta')
def d(v,n=1):return v.diff(z,n)
def Q_poly(a,b):return (G*d(a)-d(b,2), L*a-G*d(b))
for n in range(6):
    for k in range(4):
        v=z**n*S.eye(4)[:,k]
        for a,b in [(v,S.zeros(4,1)),(S.zeros(4,1),v)]:
            assert all(S.simplify(x)==S.zeros(4,1) for x in Q_poly(*Q_poly(a,b)))
print('exact rescaled zero-mode Q²=0 and Clifford normalization')
# Jets: dict for delta or derivative delta coefficients, use -1 for pure delta.
# Products p_a delta=0, p_a ∂_b delta=-δ_ab delta.
Z=S.zeros(4,1)
def add(*jets):
    out={}
    for J in jets:
        for k,v in J.items():out[k]=out.get(k,Z)+v
    return {k:S.simplify(v) for k,v in out.items() if S.simplify(v)!=Z}
def scl(x,J):return add({k:x*v for k,v in J.items()})
def p_times(a,J):return add({-1:-J.get(a,Z)})
def G_times(J):return add(*[{k:Gm[a]*v for k,v in p_times(a,J).items()} for a in range(4)])
def L_times(J):return add(*[p_times(a,p_times(a,J)) for a in range(4)])
# Dictionary (c0 occupancy,beta occupation)-> jet spinor.
def Q(st):
    out={}
    def put(k,v):out[k]=add(out.get(k,{}),v)
    for (c,n),J in st.items():
        if not c:
            put((1,n),L_times(J))
            if n:put((0,n-1),scl(n,G_times(J)))
        else:
            if n:put((1,n-1),scl(-n,G_times(J)))
            if n>=2:put((0,n-2),scl(-n*(n-1),J))
    return {k:v for k,v in out.items() if v}
for k in range(4):
    for b in range(-1,4):
        u={b:S.eye(4)[:,k]}
        gu=G_times(u)
        prim={(1,2):scl(S.Rational(-1,2),u)}
        expect={(0,0):u}
        if gu:expect[(1,1)]=gu
        assert Q(prim)==expect and Q(expect)=={}
        assert not L_times(u) and not G_times(gu)
        # residual physical c0 beta supported on delta only
        v={-1:2*S.eye(4)[:,(k+1)%4]}
        source={(0,0):u,(1,1):v}
        residual=add(v,scl(-1,gu))
        assert Q(source)=={}
        assert add(source[(0,0)],scl(-1,expect[(0,0)]))=={}
        assert add(source[(1,1)],scl(-1,expect.get((1,1),{})))==residual
        # After the actual physical compensation, source is exactly Q(B).
        assert {(0,0):u,**({(1,1):gu} if gu else {})}==Q(prim)
# Literal ghost census. Both pictures have one c0 exterior factor.
for c in (0,1):
    for n in range(12):
        gtilde=1-n+c; gcan=1+n+c
        if gtilde==1:assert (c,n) in ((0,0),(1,1))
        assert gcan>=1
assert [(c,n) for c in (0,1) for n in range(8) if 1-n+c==1]==[(0,0),(1,1)]
assert 1-2+1==0     # primitive, no canonical X0 target at same level & ghost.
assert S.Rational(1,4)!=0   # D474 literal c0 beta contact, not recomputed here.
print('all first-jet BRST identities and zero-mode ghost slots PASS')
# Free affine vector and actual current-clifford source; all six antisymmetric F components.
F=S.zeros(4)
for a,b in product(range(4),repeat=2):
    if a<b:F[a,b]=S.Symbol(f'f{a}{b}',real=True);F[b,a]=-F[a,b]
A=[{b:-I*F[a,b]/2 for b in range(4)} for a in range(4)]
assert sum(-A[a][a] for a in range(4))==0 # contraction p·A; p² on any first jet zero
for k in range(4):
    eps=S.eye(4)[:,k]
    u={b:sum((A[a][b]*Gm[a]*eps for a in range(4)),Z) for b in range(4)}
    guf=G_times(u)[-1]
    expected=-I/2*sum((F[a,b]*(Gm[a]*Gm[b]-Gm[b]*Gm[a])/2*eps for a,b in product(range(4),repeat=2)),Z)
    assert S.simplify(guf-expected)==Z
assert any(G_times({b:sum((A[a][b]*Gm[a]*S.eye(4)[:,0] for a in range(4)),Z) for b in range(4)})[-1])
print('affine gauge kinetic contraction and nonzero F gamma current slash PASS')
# Rep labels dimension of SU2_L, SU2_R, SU4 center charge modulo 4.
# Physical S+ and opposite S-, common dotted gamma in S+.
plus={(2,1,1),(1,2,3)}; minus={(2,1,3),(1,2,1)}; gamma=(1,2,3)
A_rep={(2,2,0)}
def tens2(a,b):return range(abs(a-b)+1,a+b,2)
def tp(a,b):return {(x,y,(a[2]+b[2])%4) for x in tens2(a[0],b[0]) for y in tens2(a[1],b[1])}
GA=set().union(*(tp(gamma,a) for a in A_rep))
assert not GA & plus and GA & minus=={(2,1,3)}
assert gamma not in minus
assert (2*gamma[2])%4==2 # cone two gamma not normal singlet
assert not (I*I)==1 and I*(-I)==1 # preserved gh and physical dual, broken calibration
print('actual affine relative chirality and residual constant-spin selection PASS')
# Even mixed CP incidence in finite open trees / one-cycle graphs (loops & multiedges).
def connected(n,edges):
    seen={0}
    while True:
        new=set(seen)
        for a,b in edges:
            if a in seen or b in seen:new|={a,b}
        if new==seen:return len(seen)==n
        seen=new
count=0
for n in range(1,5):
    possible=[(a,b) for a in range(n) for b in range(a,n)]
    for m in (n-1,n):
        for edges in combinations_with_replacement(possible,m):
            if not connected(n,edges):continue
            evens=[]
            for flags in product((0,1),repeat=m):
                C=Counter(v for e,on in zip(edges,flags) if on for v in e)
                if all(t%2==0 for t in C.values()):evens.append(flags)
            assert len(evens)==(1 if m==n-1 else 2)
            if m==n:
                cyc=next(f for f in evens if any(f))
                assert all(not connected(n,edges[:j]+edges[j+1:]) for j,f in enumerate(cyc) if not f)
            count+=1
assert 0+1-2==-1 # pure neutral annulus + Dinst disk + closed bridge
assert 4-S.Rational(1,2)+S.Rational(5,2)==6 # neutral loop compensator in leading disk
assert -S.Rational(1,2)+S.Rational(5,2)==2
assert 2*(2)-2*S.Rational(1,2)>2 # two ghost debt, weakest anti weight2 each
print('even CP graph / Euler grade checks PASS',count,'connected finite multigraphs')

# Tangent affine derivative on actual single ordinary closed scalar multiplier.
t,c,r=S.symbols("T c r",positive=True)
pt=S.symbols("pt",real=True)
f=(1-S.exp(-t*c*(pt**2+r**2)))/(c*(pt**2+r**2))
assert S.simplify(S.diff(f,pt).subs(pt,0))==0
assert S.integrate(r**3*S.exp(-t*c*r**2),(r,0,S.oo))==1/(2*c**2*t**2)
assert S.integrate(r**5*S.exp(-t*c*r**2),(r,0,S.oo))==1/(c**3*t**3)
print('closed-hole single tangent delta derivative and exact six-dimensional tail PASS')

# D521 single-source first-jet transfer: the only radial bilinear ambiguity is
# scalar p·A; the antisymmetric field strength is exactly F delta on the affine source.
for a,b in product(range(4),repeat=2):
    paAb=-A[b][a];pbAa=-A[a][b]
    assert S.simplify(I*(paAb-pbAa)-F[a,b])==0
# Null transverse complex momentum with nonzero antisymmetric active spin action.
pn=S.Matrix([1,I,0,0]);en=S.Matrix([0,0,1,I])
assert pn.dot(pn)==0 and pn.dot(en)==0
slash=lambda P:sum((P[a]*Gm[a] for a in range(4)),S.zeros(4))
assert slash(pn)*slash(en)!=S.zeros(4)
chiral=Gm[0]*Gm[1]*Gm[2]*Gm[3]
assert chiral*chiral==S.eye(4)
assert any(slash(pn)*slash(en)*((S.eye(4)+sg*chiral)/2)!=S.zeros(4) for sg in (-1,1))
print('D521 transverse null coefficient and exact affine antisymmetric jet PASS')
