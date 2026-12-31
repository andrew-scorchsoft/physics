"""Algebraic checks: six-chiral inventory, compact Gram moment, collinear term.
Does not compute the integrated six-chiral correlator or a physical coefficient.
"""
import itertools
from collections import Counter
import sympy as S

# σ>=1 s zero modes on b leaves <=25 d before vertices.
assert all(28-3*s+6 < 32 for s in range(1,4))
# Enumerate raw capacity patterns. d surplus can be a nonzero-mode insertion.
counter=Counter()
for b in itertools.product(range(3),repeat=3):
    for u in itertools.product(range(2),repeat=6):
        excess=sum(b)+sum(u)-10
        if excess>=0:
            counter[(tuple(sorted(b)),sum(u),excess)] += 1
assert counter=={
    ((2,2,2),4,0):15, ((2,2,2),5,1):6, ((2,2,2),6,2):1,
    ((1,2,2),5,0):18, ((1,2,2),6,1):3,
    ((0,2,2),6,0):3, ((1,1,2),6,0):3}
assert sum(counter.values())==49

# Scalar b^4 after partial Grassmann Fourier transform: distinct terms.
counts=Counter(sum(choice) for choice in itertools.product((0,1),repeat=4))
assert counts=={0:1,1:4,2:6,3:4,4:1}
assert sum(counts.values())==16

# Raw paired bulk position moment. Epsilon cross-contraction, with H
# real symmetric part Y/2 and undetermined imaginary antisymmetric part.
a,b,c,d,e,f,h,A=S.symbols("M11 M12 M22 Y11 Y12 Y22 h alpha")
M=S.Matrix([[a,b],[b,c]])
Y=S.Matrix([[d,e],[e,f]])
H=Y/2+S.I*S.Matrix([[0,h],[-h,0]])
eps=S.Matrix([[0,1],[-1,0]])
assert eps.T*M*eps==M.adjugate()
assert S.expand(S.trace(M.adjugate()*H)-S.trace(M.adjugate()*Y)/2)==0
assert S.trace(M*eps)==0
assert S.simplify(-S.trace((-S.pi*A*Y).adjugate()*Y)/2-S.pi*A*Y.det())==0

# Helicity-bracket polynomial no momentum conservation assumed.
pairs=list(itertools.combinations(range(4),2))
# Both <34> and [34] vanish for the reflected collinear pair.
allowed=[pair for pair in pairs if pair!=(2,3)]
def degrees(edges):
    out=[0]*4
    for i,j in edges:out[i]+=1;out[j]+=1
    return tuple(out)
def helicity_monomials(n):
    # Weight sum zero requires equal angle and square bracket counts.
    comps=[(edges,degrees(edges)) for edges in itertools.combinations_with_replacement(allowed,n)]
    return [(ang,sq) for ang,d1 in comps for sq,d2 in comps
            if tuple(x-y for x,y in zip(d1,d2))==(2,2,-2,-2)]
assert all(not helicity_monomials(n) for n in range(4))
m8=helicity_monomials(4)
assert len(m8)>0
assert (((0,1),)*4,((0,2),(0,2),(1,3),(1,3))) in m8
# Explicit collinear spinor fixture verifies target is not accidentally zero.
la1=S.Matrix([1,2]);la2=S.Matrix([3,5])
sq1=S.Matrix([2,1]);sq2=S.Matrix([4,3]);sq3=S.Matrix([1,5])
br=lambda v,w:S.det(S.Matrix.hstack(v,w))
target=br(la1,la2)**4*br(sq1,sq3)**2*br(sq2,sq3)**2
assert target !=0
# Direct collar current integral for physical trace D=(2-6)/sqrt 8.
y,l,u=S.symbols("y l u",positive=True)
traceD=(S.Integer(2)-6)/S.sqrt(8)
assert S.simplify(S.integrate(A*traceD/(8*y*y),(y,l,u))
                  +S.sqrt(2)*A*(1/l-1/u)/8)==0
print("σ=0; 49 six-chiral capacity patterns; scalar Fourier multiplicities 1,4,6,4,1.")
print("Exact paired bulk moment: crossed = -Tr(adj(M)Y/2), same-side = 0.")
print("Collinear local degree-six four-W sector absent; degree-eight monomials:",len(m8),"sample value:",target)
print("Trace-reflected collar contraction nonzero, raw only.")
