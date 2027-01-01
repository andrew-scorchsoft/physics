"""Two-bulk slope checks in the conventions of GRAVITONS.md. Requires SymPy."""
from itertools import combinations

import sympy as s


def eq(lhs, rhs):
    diff = s.simplify(lhs - rhs)
    assert diff == 0, (lhs, rhs, diff)


# Basu disk expansion of Gamma(-a)Gamma(-b)/Gamma(1-a-b).
a, b, h, z, Z2, Z3 = s.symbols("a b h z Z2 Z3")
alpha, y, k = s.symbols("alpha y k", positive=True)
C = s.pi**3*y
sex, tex = 4*h, -2*(h+z)
u = -sex-tex
disc = s.cancel(sum(v*(a**j+b**j-(a+b)**j)/j
                    for j, v in ((2, Z2), (3, Z3))) / (a*b))
eq(disc.subs({a: alpha*sex/4, b: alpha*tex/4}), -Z2 + Z3*alpha*u/4)
eq(s.diff(-alpha*u*Z3/(4*Z2), z), -alpha*Z3/(2*Z2))
# For fixed tangent p the same tensor is used at all normal angles.
for c, d in [(3,4), (5,12), (8,15)]:
    n = s.sqrt(c*c+d*d)
    p1, p2 = s.Matrix([n,0,0,0,n,0]), s.Matrix([-n,0,0,0,c,d])
    metric = s.diag(-1,1,1,1,1,1)
    reflection = s.diag(1,1,1,1,-1,-1)
    ep = s.diag(0,1,-1,0,0,0)
    dot = lambda x, v: (x.T*metric*v)[0]
    for vec in (p1, p2):
        eq(dot(vec,vec), 0)
        assert ep*vec == s.zeros(6,1)
        assert ep*reflection*vec == s.zeros(6,1)
    eq(-2*dot(p1,reflection*p1), 4*n*n)
    eq(-2*dot(p1,p2), -2*n*(n+c))
    qsq = dot(p1,reflection*p1)/2
    a1 = 2*qsq*s.trace(ep*ep)
    a2 = 2*qsq*(s.trace(ep*reflection*ep*reflection)-s.trace(ep*ep))
    eq(2*qsq*a1-dot(p1,p2)*a2, 4*n**4*s.trace(ep*ep))

# Multiplicity of spin two in the fourth exterior power.
weight4 = [sum(w) for w in combinations([1]*4+[-1]*4, 4)]
assert weight4.count(4)-weight4.count(6) == 1
# Top on leg i or leg j at generic three-bulk kinematics.
bottom, top = s.symbols("bottom top")
hs = [1,4,9]  # parallel energies 1, 2, -3 with independent null completions
rows = [top*H + bottom*(sum(hs)-H) for H in hs]
assert s.solve([rows[0]-rows[1], rows[0]-rows[2]], [top]) == {top: bottom}
eq(s.gamma(s.Rational(1,2))/(s.sqrt(s.pi)*s.gamma(1)),1)

# Reconstruct c=Z_01 and phi=Z_23 and contract against the isotropic
# traceless covariance. Overall alpha_spin squared is twice beta squared.
Id = s.eye(2)
tau1, tau3 = s.Matrix([[0,1],[1,0]]), s.diag(1,-1)
e = s.Matrix([[0,1],[-1,0]])
kron = s.kronecker_product
blocks = (kron(e,Id), kron(tau3,e), kron(tau1,e), s.I*kron(e,tau1),
          s.I*kron(Id,e), s.I*kron(e,tau3))
coefficient = 2*sum(B[0,1]*B[2,3] for B in blocks)/6
eq(coefficient, -s.Rational(2,3))
D, K2, U, tr_rel, trace_sq = s.symbols("D K2 U tr_rel trace_sq")
# O=4P from D371, with O and P divided by beta^2.
P = coefficient*tr_rel
O = (K2/(4*C)-D)/C
relative = s.solve(O-4*P,tr_rel)[0]
eq(relative, 3*(D-K2/(4*C))/(8*C))
# Distinct pure disks and the single-disk quadratic terms.
Xn = 2*s.pi*s.sqrt(alpha)
Xp = s.pi*s.sqrt(alpha/C)
M = Xn**2*trace_sq/(6*k**2)
cross = -M*z
per = h*(Xp**2*D/4-Xn**2*(relative+trace_sq/k)/6)/(2*k)
mixed = alpha*h*s.pi**2*U/(8*k*C)
H = alpha*s.pi**2*(U+K2/(4*C))/(8*k*C)
result = 2*(mixed+per)+cross
eq(result, 2*H*h-M*(h+z))
eq(s.diff(result,z), -M)
eq(result, -H*u/2+(M-H)*tex/2)
# The test must reject a single colour trace in the distinct-leg term.
assert k.is_positive and s.simplify(relative) != 0
assert s.simplify(s.diff(result, z)+Xn**2*(relative+trace_sq/k)/(6*k)) != 0

# At unit charge the radial density is U^2 exp(-U^2/(16 C)).
def moment(width, j):
    return (16*width)**(s.Rational(j,2))*s.gamma(s.Rational(j+3,2))/s.gamma(s.Rational(3,2))


eq(Xn**2*moment(C,-1)/2,alpha/s.sqrt(y))
eq(moment(k*C,1), 8*s.sqrt(k*C/s.pi))
# The central-width transfer gives <|Tr chi|^2> =
# (3k/8)*d/dC0 E[Y], with E[Y]=R E[r] and E[r] proportional to sqrt(C0).
R, C0 = s.symbols("R C0", positive=True)
trace_from_width = 3*k*s.diff(R*moment(k*C0,1),C0).subs(C0,C)/8
Hval = alpha*s.pi**2*R*moment(k*C,1)/(8*k*C)
eq(M.subs(trace_sq,trace_from_width), Hval)
eq(Hval, alpha*R/s.sqrt(k*y))

# The Fourier factors of the all-lattice convention, both signs included.
def sigma(n,j):
    return sum(s.Integer(d)**j for d in s.divisors(n))


for j in range(1,65):
    e1, e3 = 0, 0
    for d in s.divisors(j):
        for sign in (-1,1):
            m, n = s.Integer(sign*j//d), s.Integer(sign*d)
            e1 += 2*s.pi*s.sqrt(y)*s.sqrt(m/n)/(2*s.sqrt(j*y))
            e3 += 4*s.pi*s.sqrt(y)*(m/n)/(2*s.sqrt(j*y))
    eq(e1, 2*s.pi*sigma(j,-1))
    eq(e3, 4*s.pi*s.sqrt(j)*sigma(j,-2))
    eq(e3/(2*e1),sigma(j,2)/(s.sqrt(j)*sigma(j,1)))
    if j == 2:
        eq(e3/(2*e1),5*s.sqrt(2)/6)
print("PASS: tree, spin two, top exchange, colour traces, relative and centre moments, k=1..64.")

