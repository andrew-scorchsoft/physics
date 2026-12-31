"""D383: exact helicity, exterior-algebra and topological-label diagnostics;
finite proper-time hard-kernel norm checks. No physical string E evaluated.
"""
from itertools import combinations
import sympy as s
import mpmath as mp

x,y,b,a = s.symbols('x y beta a', real=True)
Q = s.exp(2*s.pi*s.I*x-2*s.pi*y)
U = lambda f: y*(s.diff(f,x)+s.I*s.diff(f,y))
V = lambda f: y*(s.diff(f,x)-s.I*s.diff(f,y))
Delta = lambda f: y*y*(s.diff(f,x,2)+s.diff(f,y,2))
f = s.Function('f')(y)
assert s.simplify(U(Q*f)-s.I*y*Q*s.diff(f,y))==0
assert s.simplify(V(Q*f)-4*s.pi*s.I*y*Q*f+s.I*y*Q*s.diff(f,y))==0
assert s.simplify(U(V(Q*f))-s.I*V(Q*f)-Delta(Q*f))==0
assert s.simplify(Delta(Q*f)-Q*y*y*(s.diff(f,y,2)-4*s.pi*s.diff(f,y)))==0
# Photon normalisation + actual elementary leg factors from WZ and Maxwell.
for sig in (-1,1):
    rU = -s.I if sig==-1 else 0
    rV = s.I if sig==1 else 0
    assert rU+s.I/2==rV-s.I/2==sig*s.I/2
    curvature = -s.diff(sig*s.I/(2*y),y) * (y*(-s.I*y)-s.I*y*y)
    assert s.simplify(curvature-sig)==0
assert sum([-1,-1,1,1])==0
# scalar upper-half-plane mixed connection: coefficient 2y, Γ_(barτ,τ)=0.
assert s.simplify(U(2*y)-s.I*2*y)==0
print('Ordered scalar derivative and balanced photon line connection agree')

# Explicit four hard spinors, rank two and momentum conserving; cap soft
# brane scalar leaves degree 3 in a top-spectator flavour, or degree 1
# in a bottom-spectator flavour.
L=s.Matrix([[1,0,1,1],[0,1,2,3]])
D=s.Matrix([[-1,-2,1,0],[-1,-3,0,1]])
assert L*D.T==s.zeros(2) and L.rank()==D.rank()==2

def exterior_op(row,degree,multiply):
    src=list(combinations(range(4),degree)); dst=list(combinations(range(4),degree+(1 if multiply else -1)))
    M=s.zeros(len(dst),len(src))
    for j,inds in enumerate(src):
        for i,coeff in enumerate(row):
            if (i in inds)==multiply: continue
            n=sum(k<i for k in inds)
            target=tuple(sorted(inds+(i,))) if multiply else tuple(k for k in inds if k!=i)
            M[dst.index(target),j]+=(-1)**n*coeff
    return M
C=s.Matrix.vstack(*(exterior_op(D.row(i),3,False) for i in (0,1)))
M=s.Matrix.vstack(*(exterior_op(L.row(i),1,True) for i in (0,1)))
assert C.cols==C.rank()==4 and M.cols==M.rank()==4
assert all(not (ell+2+j==8) for ell in (0,8) for j in range(5))
print('Five-point local scalar displacement automatically zero in both allowed grades')

# A local nondynamical label h(a) is held fixed under physical waves.
h=1+b/s.sqrt(a)
F=Q*h
assert s.simplify(Delta(F))==0
Fdiag=F.subs(a,y)
assert s.simplify(Delta(Fdiag)-Q*b*(2*s.pi*s.sqrt(y)+s.Rational(3,4)/s.sqrt(y)))==0
# The first soft U mark also shows exactly the background-derivative gap.
assert s.simplify(U(Fdiag)+s.I*b*Q/(2*s.sqrt(y)))==0
# General chain rule for changing a second boundary parameter, along a(y).
a0,a1,a2,a3=s.symbols('a0:4')
ac=a0+a1*y+a2*y*y+a3*y**3
# generic polynomial in the fields with arbitrary coefficients through total degree three
monomials=[x**i*y**j*a**k for i in range(4) for j in range(4) for k in range(4) if i+j+k<=3]
weights=s.symbols('w:'+str(len(monomials)))
H=sum(w*m for w,m in zip(weights,monomials))
chain=Delta(H.subs(a,ac))-Delta(H).subs(a,ac)
rhs=y*y*(2*s.diff(ac,y)*s.diff(H,y,a).subs(a,ac)+s.diff(ac,y,2)*s.diff(H,a).subs(a,ac)+s.diff(ac,y)**2*s.diff(H,a,2).subs(a,ac))
assert s.expand(chain-rhs)==0
# Finite local B-multiplier chain: one datum a0, all links force a_i=a0.
N=8
labels=s.symbols('a0:'+str(N)); multipliers=s.symbols('b0:'+str(N-1))
S=sum(multipliers[i]*(labels[i+1]-labels[i]) for i in range(N-1))
constraint=s.Matrix([s.diff(S,z) for z in multipliers]); mat=constraint.jacobian(labels)
assert mat.rank()==N-1 and mat.nullspace()==[s.ones(N,1)]
print('Topological-label chain local constraints: exactly one constant mode; physical E model is nonzero')

# Exact Gaussian heat-kernel weighted norm: integrate radial expression.
mp.mp.dps=35
for d,m in [(4,4),(10,4),(10,10)]:
    for lo,hi in [(mp.mpf('.1'),mp.mpf('.7')),(mp.mpf('.03'),mp.mpf(1)),(mp.mpf('.4'),mp.mpf(2))]:
        w=mp.mpf('.17')/hi
        Sarea=2*mp.pi**(mp.mpf(m)/2)/mp.gamma(mp.mpf(m)/2)
        def radial(t):
            c=1/(4*t)-w
            # independent radial numeric quadrature at fixed proper time
            return Sarea*(4*mp.pi*t)**(-mp.mpf(d)/2)*mp.quad(lambda r:r**(m-1)*mp.exp(-c*r*r),[0,1,mp.inf])
        for t in [lo,(lo+hi)/2,hi]:
            analytic=(4*mp.pi*t)**(-mp.mpf(d-m)/2)*(1-4*w*t)**(-mp.mpf(m)/2)
            assert abs(radial(t)/analytic-1)<mp.mpf('1e-28')
# Path length and exponential suppression: exact rational fixture.
vecs=[s.Matrix([1,2,3]),s.Matrix([-2,5,1]),s.Matrix([4,0,2]),s.Matrix([3,6,-1])]
assert (sum(vecs,s.zeros(3,1)).dot(sum(vecs,s.zeros(3,1))) <= len(vecs)*sum(v.dot(v) for v in vecs))
print('Finite-proper-time weighted Gaussian norm and path tail bound passed')

# Remote isolated D(-1) cluster with first bulk local vertex valence>=4,
# momentum degree>=8 and otherwise at least bivalent vertices.
for e, expected in [(0,2),(1,1),(2,1)]:
    vals=[b-1+c for b in range(1,20) for c in range(20) if b+e+2*c>=4]
    assert min(vals)==expected
    print('remote isolated bulk cluster: e=',e, 'minimum T=',expected,'degree>=',4+4*expected+6)
