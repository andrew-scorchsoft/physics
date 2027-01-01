"""Exact BPS/curvature/source-algebra diagnostics only; not string amplitudes."""
import sympy as s

x, A, B, b, bp = s.symbols('x A B b bp', positive=True)
u = s.sqrt((1+(x*b)**2)*(1+(x*bp)**2))
v = 1-x*x*b*bp
# The infinite-B BPS deficit is even; verify the leading coefficient.
gap = s.series(A*(1-v/u),x,0,4).removeO()
assert s.simplify(gap-A*(b+bp)**2*x**2/2)==0

mom = lambda d: s.gamma(s.Rational(3+d,2))/s.gamma(s.Rational(3,2))
assert s.simplify(mom(1)-2/s.sqrt(s.pi))==0
assert s.simplify(mom(-1)-mom(1))==0
assert s.simplify(mom(2)-s.Rational(3,2))==0
M=s.Matrix([[mom(1),mom(-1)],[s.sqrt(s.pi)*mom(2)/2,s.sqrt(s.pi)/2]])
assert s.simplify(M.det()+s.Rational(1,2))==0
assert s.simplify((M*s.Matrix([A,-A]))[1]-s.sqrt(s.pi)*A/4)==0

# N=2 source slope and phase: compare independent S and K terms.
q,l=s.symbols('Q L')
v_mean=s.simplify(s.sqrt(s.pi)*mom(1)/2)
phase=s.simplify(s.sqrt(s.pi)*mom(-1)/4)
assert v_mean==1 and phase==s.Rational(1,2)
assert s.expand(2*q*v_mean-l*phase+(l-4*q)/2)==0

# Exact pair combinatorics: diagonal pair marks give (N-1) S.
# Full dot products among null vectors sum to total square/2.
for n in range(2,9):
    qv=s.symbols('q:'+str(n))
    assert s.expand(sum(qv[i]+qv[j] for i in range(n) for j in range(i+1,n))-(n-1)*sum(qv))==0
    dots={(i,j):s.Symbol(f'd{i}{j}') for i in range(n) for j in range(i+1,n)}
    G=s.zeros(n)
    for (i,j),d in dots.items(): G[i,j]=G[j,i]=d
    ones=s.ones(n,1)
    assert s.expand((ones.T*G*ones)[0]/2-sum(dots.values()))==0
print("BPS evenness, protected derivative-source slope, affine multiplicities and invertible two-moment test passed.")

# The weaker labelled variant: all null full vectors, normal projections
# distinguished from full dot products. The scalar polynomial basis is
# [Q_top, S_bottom, K_perp^2, K_perp dot k_top].
from itertools import product
for energies in [(1,1,-2), (1,1,1,-3)]:
    rows=[]
    for axes in product(range(3),repeat=len(energies)):
        normals=[]
        for e,ax in zip(energies,axes):
            a=s.zeros(3,1); a[ax]=abs(e); normals.append(a)
        K=sum(normals,s.zeros(3,1))
        qT=normals[0].dot(normals[0])
        SB=sum(z.dot(z) for z in normals[1:])
        rows.append([qT,SB,K.dot(K),K.dot(normals[0])])
    # Also vary energy distribution, e.g. make top leg heavier.
    for es in [(2,-1,-1)] if len(energies)==3 else [(3,-1,-1,-1)]:
        for axes in product(range(3),repeat=len(es)):
            normals=[]
            for e,ax in zip(es,axes):
                a=s.zeros(3,1); a[ax]=abs(e); normals.append(a)
            K=sum(normals,s.zeros(3,1))
            rows.append([normals[0].dot(normals[0]),sum(z.dot(z) for z in normals[1:]),K.dot(K),K.dot(normals[0])])
    assert s.Matrix(rows).rank()==4
    n=len(energies)
    dots={(i,j):s.Symbol(f'D{i}{j}') for i in range(n) for j in range(i+1,n)}
    kt=sum(dots[0,j] for j in range(1,n))
    k2=2*sum(dots.values())
    assert s.expand(sum(dots[i,j] for i in range(1,n) for j in range(i+1,n))-k2/2+kt)==0
print("Labelled N=3,4 invariant independence and fixed-top/bottom pair checks passed.")
