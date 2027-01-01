"""Exact checks for IKKT-TWO.md. Python 3 and SymPy."""
from math import comb
from sympy import (I, Matrix, Rational as Q, conjugate, diag, expand, eye,
                   factor, gcd, im, kronecker_product as kron, re, simplify,
                   sqrt, symbols, zeros)

X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
S = [X, Y, Z]
basis = [X, I*eye(2), Z, Y]
h = symbols("h", positive=True)
c, s = symbols("c s", real=True)
a = sqrt(h)/sqrt(1+h)
b = sqrt(h)*sqrt(1+h)
d = 1/a
A = [-d*Z/2, zeros(2), a*X/2, b*Y/2]
E = [-2*c, -2*h*c-2*I*(1+h)*s, 2*I*s, 2*(1+h)*c+2*I*h*s]
x0 = 4*c/3


def bracket(U, V):
    return U*V-V*U


def sector_test():
    l, m = symbols("l m", nonnegative=True)
    w = diag(l, m)
    W = Matrix(3, 3, lambda i, j: (w*S[i].T*w.H*S[j]).trace()/sqrt(2))
    N, q = l*l+m*m, (l*m)**2
    assert (W-diag(sqrt(2)*l*m, -sqrt(2)*l*m, N/sqrt(2))).expand() == zeros(3)
    W2 = sum(((w*g.T*w.H)**2).trace() for g in S)
    assert expand(W2-N**2-2*q) == 0
    assert expand(2*W2/3-((W.T*W).trace()-2*q)-(l*l-m*m)**2/6) == 0
    U = Matrix(3, 3, symbols("u:9"))
    p = [sum((U[i,j]*S[j] for j in range(3)), zeros(2)) for i in range(3)]
    M = Matrix(3, 3, lambda i, j:
               2*I*(bracket(p[(i+1)%3], p[(i+2)%3])*S[j]).trace()/sqrt(2))
    assert (M+4*sqrt(2)*U.cofactor_matrix()).expand() == zeros(3)
    assert expand(U.cofactor_matrix().det()-U.det()**2) == 0
    delta, norm, cov = symbols("delta norm cov")
    beta2 = 6*q
    T2 = N**2-4*q
    square = (2*c/sqrt(3))**2*norm + 3*(W.T*W).trace() + 4*c*cov
    M = square/2+T2/4-beta2/2
    assert expand(M+(2*delta-1)*norm/3-(delta*norm+W2+2*c*cov)).subs(
        c**2, (1+delta)/2).expand() == 0
    # eta = 1/100 gives 2 eta N^2 < beta^2/8 on the small-M face.
    eta = Q(1, 100)
    assert 2*eta < 6*(1-4*eta)/32
    print("PASS two-colour orientation, square completion and face gap")


def edge_test():
    R, L = symbols("R L", positive=True)
    cover = (R**2/L**2)**6*(L**2/R)**12
    assert simplify(cover-L**12) == 0
    # All mixed rows are used by the trace lambdas. The traceless
    # diagonal rows can now use only off-diagonal adjoint rows.
    off_rows = 16*2
    diag_rows = 16
    pf_bound = L**8*(L**2/R)**diag_rows * R**((off_rows-diag_rows)//2)
    assert simplify(pf_bound-L**40/R**8) == 0
    weight = cover * L**8 * L**(-12) * R**(-12) * pf_bound
    assert simplify(weight - L**48/R**20) == 0
    assert simplify(weight.subs(L, R**Q(1, 3))-R**(-4)) == 0
    print("PASS endpoint volume, Pfaffian count and dyadic exponent")


def moment_test():
    gram = Matrix(4, 4, lambda j, k: (basis[j].H*basis[k]).trace()/2)
    assert gram == eye(4)
    z = symbols("z:4")
    W = sum((m*t for m, t in zip(basis, z)), zeros(2))/sqrt(2)
    assert expand(2*W.det()+sum(t**2 for t in z)) == 0
    spin = zeros(4)
    cost = 0
    for j, G in enumerate(S):
        F = 2*I*((c-I*s)*bracket(A[(j+1)%3], A[(j+2)%3])
                 + (c+I*s)*bracket(A[j], A[3]))
        desired = [-(1+h)*(c+I*s), -(c-I*s), -h*(c+I*s)][j]*G
        assert (F-desired).applyfunc(simplify) == zeros(2)
        cost += (F**2).trace()
        spin += Matrix(4, 4, lambda m, n:
                       (basis[m].H*F*basis[n]*G.T).trace()/2)
    assert (spin-diag(*E)).applyfunc(simplify) == zeros(4)
    assert simplify(cost-4*(1+h+h**2)*(c**2-s**2)-8*I*c*s*h*(1+h)) == 0
    delta = symbols("delta", real=True)
    rate = 8*(1+delta)/6-4*(1+h+h**2)*delta
    assert expand(rate-Q(4, 3)*(1-(2+3*h+3*h**2)*delta)) == 0
    assert (2+3*h+3*h**2).subs(h, Q(1, 4)) == Q(47, 16)
    v = symbols("v")
    gap = Q(8, 3)*(1+(1-2*v)**2/2) - (2-3*v/2)**2
    assert expand(gap-2*v/3-37*v**2/12) == 0
    assert Q(25, 16) < Q(8, 3)
    print("PASS moment maps, orthonormal frame, gap and growth rate")


def normal_test():
    # Use a real perturbation parameter u for all normal coordinates at once.
    u, y, R = symbols("u y R", real=True)
    f = symbols("f:3", real=True)
    g = symbols("g:3", real=True)
    z = [R]+[u*(m+I*n) for m, n in zip(f, g)]
    norm = sum(q*conjugate(q) for q in z)
    det = sum(q*q for q in z)
    cross = 2*sum(q*conjugate(q)*e for q, e in zip(z, E))
    F = norm**2 + det*conjugate(det)/2 + cross
    T2 = norm**2 - det*conjugate(det)
    # The occupied modulus occurs only as R^2.
    def jet(P):
        P = P.expand().subs(R**2, x0+u*y).expand()
        assert not P.has(R)
        return [P.coeff(u, j) for j in range(3)]
    target = 3*y**2/2 + sum((3*x0+2*e)*m**2+(x0+2*e)*n**2
                              for m, n, e in zip(f, g, E[1:]))
    assert jet(F) == [-8*c**2/3, 0, target.expand()]
    assert jet(T2) == [0, 0, (4*x0*sum(n*n for n in g)).expand()]
    # A spectator changes the Gram matrix by u^2 H, with H Hermitian.
    p, q, v, w = symbols("p q v w", real=True)
    G = x0*eye(2)/2+u**2*Matrix([[p, v+I*w], [v-I*w, q]])
    assert expand(G.trace()**2+2*G.det()).coeff(u, 2) == expand(3*x0*(p+q))
    assert expand(G.trace()**2-4*G.det()).coeff(u, 2) == 0
    print("PASS full normal two-jet and the spectator contribution")


def moments_test():
    r = symbols("r", real=True)
    B = [expand((x0+2*e).subs({c: 1, s: r})) for e in E[1:]]
    for n in [2, 4]:
        num = 0
        for j in range(n+1):
            for l in range(n-j+1):
                term = 1
                for m, z in zip([j, l, n-j-l], B):
                    term *= comb(2*m, m)*z**(n-m)
                num += term
        assert expand(num.expand().coeff(h, 2*n)
                      - comb(2*n, n)*(-16*(1+I*r)**2)**n) == 0
        explicit = num.subs(h, Q(1, 4)).expand()
        assert gcd(re(explicit), im(explicit)) == 1
    print("PASS both complex Gaussian moments, including shape 1/4")


def projected_source_test():
    # Compute the trace derivative in the imaginary normal directions.
    root, t = symbols("root t", real=True)
    V = symbols("V:3", real=True)
    W = (root*basis[0]+I*t*sum((v*g for v, g in zip(V, basis[1:])),
                                zeros(2)))/sqrt(2)
    triplet = [(W*m.T*W.H).expand() for m in S]
    assert [m.subs(t, 0) for m in triplet] == [
        root**2*X/2, root**2*Y/2, -root**2*Z/2]
    assert [m.trace().expand().coeff(t, 1) for m in triplet] == [
        -2*root*v for v in V]
    # The only large position is -d Z/2. Suppress the common phase.
    col = Matrix([(m.subs(t, 0)*(-Z/2)).trace() for m in triplet])
    assert col == Matrix([0, 0, root**2/2])
    top = col.dot(col)*4*root**2*sum(v*v for v in V)
    assert expand(top-(2*root*col.dot(Matrix(V)))**2) == (
        root**6*(V[0]**2+V[1]**2)).expand()

    r = symbols("r", real=True)
    b = [1-3*I*r, 1+3*I*r, Q(4)]
    moment = 0
    for j in range(3):
        for l in range(3-j):
            m = [j, l, 2-j-l]
            term = 2
            for q, z in zip(m, b):
                term *= comb(2*q, q)/(4*z)**q
            moment += term*sum((2*m[i]+1)/(2*b[i]) for i in range(2))
    numerator = 1053*r**4+4986*r**2-419
    assert simplify(moment+numerator/(64*(1+9*r**2)**3)) == 0
    assert numerator.subs(r**2, Q(1, 3)) > 0
    assert Q(52, 3)-18 == -Q(2, 3)
    print("PASS D371 trace jet, coupled Gaussian moment and edge margin")


def adjoint_test():
    def adj(M):
        return Matrix(3, 3, lambda i, j: (S[i]*bracket(M, S[j])).trace()/2)

    u, v, w = symbols("u v w")
    D = (kron(X, adj(u*Z))+kron(Z, adj(v*X))+kron(I*eye(2), adj(w*Y)))
    assert factor(D.det()) == 256*u**2*v**2*w**2
    assert simplify(256*(a*b*d/8)**2-4*h*(1+h)) == 0
    k, e = symbols("k e", integer=True)
    L = (8*k**2+8*(k**2-1)+8*k)/2
    M = 64*k**2
    leading = 4*(k**2-1-3*e)-(4*k-4)
    exponent = 2*k+1-4*k+leading
    assert expand(exponent-(4*k**2-6*k+1-12*e)) == 0
    assert exponent.subs({k: 2, e: 0}) == 5
    margin = leading.subs(e, 2*(k**2-1))-(L/2+7-M)
    assert expand(margin) == 40*k**2-6*k+19
    print("PASS adjoint determinant, saddle powers and full-ball error margin")


if __name__ == "__main__":
    sector_test()
    edge_test()
    moment_test()
    normal_test()
    moments_test()
    projected_source_test()
    adjoint_test()
