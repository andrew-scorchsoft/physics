"""D379: exact checks on low-order local multiplication, normal charts and tails."""
from itertools import combinations, product
from math import factorial
import sympy as s


def candidates(opens, spectators, degree):
    """Necessary dominance and weight tests, generic full-rank parallel kinematics."""
    b = (2,)*opens + tuple(spectators)
    n = len(b)
    assert n >= 4
    for a in range(degree+1):
        d = degree - a
        for m in range(2, n-1):
            if 2*(a-d) != 4*m - sum(b):
                continue
            high = (d, d) + (4,)*(m-2) + (0,)*(n-2-m) + (4-a, 4-a)
            if (high == tuple(sorted(high, reverse=True)) and
                    min(b) >= high[-1] and max(b) <= high[0]):
                yield a, d, 4*m


# One parallel open loop: all external splits and their lower brane subtrees.
legs = [2, 2, 2, 2, 4, 0]
hits = set()
for k in range(1, 6):
    for side in combinations(legs, k):
        if k == 1:  # A3 or B12
            continue
        o = side.count(2)+2
        spec = tuple(b for b in side if b != 2)
        for p in range(o+1):
            if list(candidates(o, spec, p)):
                hits.add((o, spec, p))
assert hits == {(4, (), 4)}
# Reversed B14 grades absent. The ordinary opposite orientation can survive.
for spec in (0, 4):
    assert list(candidates(4, (spec,), 8)) == [(4, 4, 8+spec)]
    assert not list(candidates(3, (spec,), 3))
    assert not list(candidates(3, (spec,), 5))
assert not list(candidates(2, (4, 0), 6))
assert list(candidates(4, (4, 0), 8)) == [(4, 4, 12)]
assert not list(candidates(5, (), 5)) and not list(candidates(5, (), 7))
assert list(candidates(5, (), 9)) == [(4, 5, 8), (5, 4, 12)]
# Weight-zero minus weight-one counts the SU(2) singlets in Sym^5(spin 1).
w = [p-r for p,q,r in product(range(6), repeat=3) if p+q+r == 5]
assert w.count(0)-w.count(1) == 0
print('Parallel open leading cut contact candidates', hits)

# At a generic four-leg rank-one L, all channel factors have simple zeros.
x = s.symbols('x')
L4 = s.Matrix([[-3,-4,1,1],[-5*x,-7*x,x,2*x]])
D4 = s.Matrix([[1,0,1,2],[0,1,1,3]])
assert L4*D4.T == s.zeros(2)
for pair in combinations(range(4),2):
    ds = D4[:,pair].det()*L4[:,pair].det()
    assert ds.subs(x,0) == 0 and ds.diff(x) != 0
print('Simple simultaneous four-point channel zeros at generic rank drop')

# Dual-isotropic regular bulk frame. At Pf R=0 a decomposable nonzero R
# has rank 2. Verify the Pluecker minors linearly after removing one R.
a,b,c,d,e,f = s.symbols('a b c d e f')
R = s.Matrix([[0,a,b,c],[-a,0,d,e],[-b,-d,0,f],[-c,-e,-f,0]])
dual = s.Matrix([[0,f,-e,d],[-f,0,c,-b],[e,-c,0,a],[-d,b,-a,0]])
z = a*f-b*e+c*d
assert (R*dual.T - z*s.eye(4)).expand() == s.zeros(4)
for i,j in combinations(range(4),2):
    for k,l in combinations(range(4),2):
        u = R.extract((i,j),(k,l)).det()-R[i,j]*R[k,l]
        assert s.rem(u,z,f) == 0
G = s.zeros(8)
G[:4,4:] = G[4:,:4] = s.eye(4)
X = s.diag(s.eye(4), -R)
Y = s.zeros(8)
Y[:4,4:] = s.eye(4)
Y[4:,:4] = -dual
assert (X*G*Y.T-s.diag(s.eye(4),z*s.eye(4))).expand()==s.zeros(8)
assert (X.det()-z**2).expand()==0
assert all(ell+2+j != 8 for ell in (0,8) for j in range(5))
print('Normal dual chart, rank-two minors and forbidden displacement residue OK')

# B13 would-be contact. Use L D^t = -diag(1,t), V=L[1,:].
t = s.symbols('t')
D = s.Matrix([[1,0,2],[0,1,3]])
L = s.Matrix([[-3,-3,1],[-2,-3-t,1]])
assert L*D.T == -s.diag(1,t)
U = D.row(0).cross(D.row(1))
V = L.row(1)
assert V.subs(t,0) == U
# eta^6, flavours 1234, theta_3 in each flavour, nonzero Laurent coefficient.
assert s.residue(t*U[2]**2*V[2]**2/t**2,t,0) == 1
print('B13 dimension-three candidate has a physical conversion denominator')

# First two factors are 1/r^2, third is 1/(r^2+m^2).
u,m,M = s.symbols('u m M', positive=True)
assert s.simplify(s.integrate(u/(u**2+m**2),(u,0,M))-
                  s.log(1+M**2/m**2)/2)==0
# SWY leading h/sqrt(a)=Z/sqrt(Y), Y~Gamma(n+3/2), Z~Gamma(3).
for n in range(3):
    j = 2*n+3
    C = s.factorial(j+2)/(2*s.gamma(s.Rational(j,2)+1))
    assert C == factorial(j+2)*2**((j-1)//2)/s.factorial2(j)/s.sqrt(s.pi)
    print('P(h>H) upper bound for row', n, ':', C, '*(sqrt(a)/H)^',j)
