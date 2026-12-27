"""Symbolic checks of the Einstein–NLED dipoles in dipole.md.

Coordinates (t,r,u=cos(theta),phi), Y=u. The metric and two-form amplitudes
are varied directly. Frequencies only stand for derivatives. No frequency
division or particular radial profile is used.
"""
from itertools import product

from sympy import Matrix, Symbol, diag, diff, factor, pi, sqrt, symbols, zeros


r, u, q, d = symbols("r u q d")  # d = d/dt on a single linear perturbation
f, z, a, s = symbols("f z a s")
S = 1-u**2
L = a*r**2/(16*pi*q**2)
D = Symbol("D")  # L_F - 2 F L_GG
fp = (z-2+2*f)/r
rules = {f: fp, z: (a-z)/r, a: -2*s*a/r, s: Symbol("s_r"), D: Symbol("D_r")}


def dr(x):
    """Radial differentiation, with background field equations imposed."""
    return diff(x, r) + sum(diff(x, v)*rules[v] for v in x.free_symbols & rules.keys())


def jet(name):
    b, b1, b2 = symbols(f"{name} {name}1 {name}2")
    rules.update({b: b1, b1: b2})
    return b, b1, b2


def part(i, x, linear=True):
    if i == 0:
        return d*x if linear else 0
    if i == 1:
        return dr(x)
    return diff(x, u) if i == 2 else 0


def zero(x):
    residue = factor(x)
    assert residue == 0, residue


I = range(4)
g = diag(-f, 1/f, r**2/S, r**2*S)
gi = g.inv()
F = zeros(4)
F[2, 3], F[3, 2] = -q, q
FF = gi*F*gi
C = FF*F.T


def christoffel(h, inv, linear):
    return {(i, j, k): sum(inv[i, b]*(part(j, h[b, k], linear)
                       + part(k, h[b, j], linear) - part(b, h[j, k], linear))/2
                       for b in I if inv[i, b] != 0) for i, j, k in product(I, repeat=3)}


G = christoffel(g, gi, False)


def ricci(A, B, linear):
    def component(i, j):
        return sum(part(k, A[k, i, j], linear) - part(j, A[k, i, k], linear)
                   + sum(A[k, k, b]*B[b, i, j] - A[k, j, b]*B[b, i, k]
                         + (B[k, k, b]*A[b, i, j] - B[k, j, b]*A[b, i, k] if linear else 0)
                         for b in I) for k in I)
    return Matrix(4, 4, component).applyfunc(factor)


R = ricci(G, G, False)


def field_equations(h, perturbation, odd_metric=False):
    """Return delta(G^i_j-8 pi T^i_j) and delta[partial_i(sqrt(-g) Z^ij)]."""
    hi = -gi*h*gi
    A = christoffel(h, gi, True)
    B = christoffel(g, hi, False)
    dG = {key: factor(A[key]+B[key]) for key in G}
    dR = hi*R + gi*ricci(dG, G, True)
    dEinstein = dR - dR.trace()*diag(1, 1, 1, 1)/2
    b = perturbation - perturbation.T
    dFF = hi*F*gi + gi*b*gi + gi*F*hi
    dC = dFF*F.T + FF*b.T
    dF = dC.trace()/4
    dL = L*(s-1)*r**4/q**2*dF
    dT = L*dC + dL*C - L*dF*diag(1, 1, 1, 1)
    flux = r**2*(L*dFF + (dL+L*(gi*h).trace()/2)*FF)
    if odd_metric:  # parallel electric response contains the second invariant
        dual_tr = -q/r**2
        dG_invariant = dual_tr*b[0, 1]
        L_GG = (L-D)*r**4/q**2
        flux[0, 1] += r**2*L_GG*dG_invariant*dual_tr
        flux[1, 0] = -flux[0, 1]
    Maxwell = [factor(sum(part(i, flux[i, j]) for i in I)) for j in I]
    return (dEinstein - 8*pi*dT).applyfunc(factor), Maxwell


A, A1, A2 = jet("A")
B, B1, B2 = jet("B")
h, h1, h2 = jet("h")
p, p1, p2 = jet("p")
metric = diag(f*A*u, h*u/f, 0, 0)
metric[0, 1] = metric[1, 0] = B*u
form = zeros(4)
form[0, 3], form[1, 3], form[2, 3] = q*d*p*S/2, q*p1*S/2, -q*p*u
even_metric, even_form = metric, form - form.T
even, em = field_equations(metric, form)

j, j1, j2 = jet("j")
e, e1, e2 = jet("e")
x, x1, x2 = jet("x")
v, v1, v2 = jet("v")
metric = zeros(4)
metric[1, 3] = metric[3, 1] = -j*S
form = zeros(4)
form[0, 1], form[0, 2], form[1, 2] = e*u, x, v
odd, om = field_equations(metric, form, True)


def lie(tensor, vector):
    """Lie derivative of a covariant two-tensor along the gauge vector."""
    def component(i, j):
        return sum(vector[k]*part(k, tensor[i, j], False)
                   + tensor[k, j]*part(i, vector[k]) + tensor[i, k]*part(j, vector[k])
                   for k in I)
    return Matrix(4, 4, component)


def check_even():
    # Read the constraints and Maxwell equation off the linearised tensors.
    tt = -r**2*even[0, 0]/u
    tr = r**2*even[1, 0]/(f*u)
    rr = r**2*even[1, 1]/u
    ru = -2*r*even[1, 2]
    E = 1-f-d**2*r**2
    zero(tt - (dr(r*f*h)+h-a*p/2))
    zero(tr - (B+d*r*h))
    zero((rr-ru).subs(B, -d*r*h) - z*(A-h)/2 - E*h - a*(p+f*r*p1)/2)
    # If the two diagonal amplitudes were equal, only the trivial mode survives.
    zero((rr+tt).subs({B: -d*r*h, A: h, A1: h1}) - 2*(1-d**2*r**2)*h)
    wave = dr(f*L*p1)/L - d**2*p/f - 2*s*p/r**2
    zero(2*em[3]/(q*L) - wave - (A-h)/r**2)

    # Check the invariant equation both ways, including every Einstein component.
    y, y1, y2 = jet("y")
    w = Symbol("w")
    c = a/z
    rules[w] = (c*y-w/f)/r
    mass = (2*s-a+4*c*(1+f*(s-1))+2*f*c**2)/r**2
    h0 = z*w/(2*f)
    b0 = -d*r*h0
    p0 = y+w
    a0 = h0 - E*w/f - c*((1+f*c)*y+f*r*y1)
    transformed = (dr(f*L*dr(p0))/L - d**2*p0/f - 2*s*p0/r**2 + (a0-h0)/r**2)
    invariant = dr(f*L*y1)/L - d**2*y/f - mass*y
    zero(transformed - invariant)
    zero(dr(r*f*h0)+h0-a*p0/2)
    # Residual gauge mode, any t dependence. The bare p equation has nonzero residual.
    pure = {y: 0, y1: 0, y2: 0}
    zero((a0-h0).subs(pure) + E*w/f)
    zero((transformed-(a0-h0)/r**2).subs(pure) - E*w/(r**2*f))
    rules[y1] = -invariant.subs(y2, 0)/f
    solved = {p: p0, p1: dr(p0), p2: dr(dr(p0)), h: h0, h1: dr(h0),
              A: a0, A1: dr(a0), A2: dr(dr(a0)), B: b0, B1: dr(b0)}
    for term in set(even) | set(em):
        zero(term.xreplace(solved))
    # w=-2C, xi^a=-r^2 grad^a C Y, xi^A=C grad^A Y.
    xi = Matrix([-r**2*d*w*u/(2*f), -r*w*u/2, -w*S/2, 0])
    for background, variation in [(g, even_metric), (F, even_form)]:
        for term in lie(background, xi) - variation.xreplace(solved):
            zero(term.subs(pure))
    print("Type II: all components, residual gauge, sourced and invariant equations pass")


def check_odd():
    P, P1, P2 = jet("P")
    J = Symbol("J")
    solved = {e: P/(r**2*D), e1: dr(P/(r**2*D)),
              x: f*P1/(2*L), v: d*P/(2*f*L)-q*j/r**2}
    solved[v1] = dr(solved[v])
    for term in om:
        zero(term.xreplace(solved))
    # Einstein equations are exactly the two derivatives of J.
    charge = -r**2*d*j-8*pi*q*P
    zero(odd[0, 3].xreplace(solved) + S*dr(charge)/(2*r**2))
    zero(odd[1, 3].xreplace(solved) - S*d*charge/(2*r**2))
    for term in g*odd - (g*odd).T:
        zero(term)
    assert all(odd[i, k] == 0 for i, k in product(I, repeat=2)
               if (i, k) not in {(0, 3), (1, 3), (3, 0), (3, 1)})
    # Bianchi identity e=x'-v_dot; here j_dot is eliminated, never j.
    bianchi = dr(solved[x]) - d*solved[v] - solved[e]
    rhs = dr(f*P1/L)-d**2*P/(f*L)-(2*L/D+a)*P/(L*r**2)-2*q*J/r**4
    zero(2*bianchi - rhs.subs(J, charge))
    print("Type I: Maxwell equations, rotation integral and sourced equation pass")


def check_canonical():
    # Weight U^2 is L in II and 1/L in I. Psi=U times the old amplitude.
    psi, psi1, psi2 = jet("psi")
    for weight in (L, 1/L):
        U = sqrt(weight)
        zero(dr(f*weight*dr(psi/U))/U - dr(f*psi1) + dr(f*dr(U))*psi/U)
    print("Both conversions to canonical wave equations pass")


def check_limits():
    # Moreno & Sarbach, eq. (47), after the FP map, with lambda=0.
    c = a/z
    polar = 2*s - a + 4*c*(1+f*(s-1)) + 2*f*c**2
    c1 = 1-f + (1-f-r*fp)
    zero(polar - (2*s + c*(c1+4*f*s+2*f*c)))
    # Maxwell: Burko, eq. (87), after converting the tortoise potential.
    m = Symbol("m")
    N = 1-2*m/r+q**2/r**2
    varpi = 3*m-2*q**2/r
    W = 3*m*r*N/varpi**2 + m/varpi
    U = 3*m*W + varpi-m
    maxwell = {s: 1, f: N, a: 4*q**2/r**2, z: r*diff(N, r)+2*(1-N)}
    zero(polar.subs(maxwell)-(U+3*m*W)/r)
    zero(((2*L/D+a).subs(D, L)).subs(maxwell) - 2 - 4*q**2/r**2)
    J = Symbol("J")
    L0 = 1/(4*pi)
    particular = -q*L0*J/(3*m*r)
    zero(diff(N*diff(particular, r), r) - (2/r**2+4*q**2/r**4)*particular
         - 2*q*L0*J/r**4)
    print("Moreno–Sarbach and Reissner–Nordström limits pass")


if __name__ == "__main__":
    check_even()
    check_odd()
    check_canonical()
    check_limits()
