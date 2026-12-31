"""Exact checks for the simultaneous IKKT continuation. Python 3 + SymPy."""
from sympy import (I, Matrix, Rational, diag, expand, eye, kronecker_product as kron,
                   simplify, sqrt, symbols, zeros)


def bracket(a, b):
    return a * b - b * a


pauli = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1)]
sx, sy, sz = pauli
eps = I * sy


def moments(a):
    return [2 * I * (bracket(a[(j + 1) % 3], a[(j + 2) % 3])
                     + bracket(a[j], a[3])) for j in range(3)]


def check_planes():
    x, p, r, delta, k = symbols("x p r delta k", real=True)
    for n in range(2, 12):
        h = diag(1, *([-Rational(1, n - 1)] * (n - 1)))
        shift = zeros(n)
        for j in range(1, n):
            shift[j - 1, j] = sqrt(Rational(n - j, n - 1))
        assert bracket(shift, shift.H) == h
        assert (h**2).trace() == Rational(n, n - 1)
        for pair in (0, 2):
            a = [zeros(n) for _ in range(4)]
            a[pair] = shift + shift.H
            a[pair + 1] = -p * I * (shift - shift.H) / 4
            assert moments(a) == [zeros(n), zeros(n), -p * h]
            w = zeros(n, 2)
            w[0, 0] = 1
            w3 = w * sz * w.H
            assert ((x*w3 - p*h)**2).trace().expand() == (
                x**2 - 2*x*p + Rational(n, n - 1)*p**2)
    margin = delta*r*k/(k-1) - (1+delta*r)/2
    assert simplify(2*(k-1)*margin - ((k+1)*delta*r-(k-1))) == 0
    assert simplify(k*(5*delta - 1+(1+delta)/k) - ((5*k+1)*delta-(k-1))) == 0
    # Pauli completeness, including the transpose in the W convention.
    for a in range(2):
        for b in range(2):
            for i in range(2):
                for j in range(2):
                    assert sum(m.T[a,b]*m.T[i,j] for m in pauli) == (
                        2*(a == j)*(b == i) - (a == b)*(i == j))
    # Independent non-conjugate rectangular variables and the two swaps.
    for n in [2, 4]:
        X, Y = Matrix(n,2,range(1,2*n+1)), Matrix(2,n,range(2*n,0,-1))
        X[1,1], Y[0,1] = 2*I, 3-I
        W = [X*m.T*Y for m in pauli]
        d = (X.H*X).trace()*(Y*Y.H).trace()
        b = (X.H*X*Y*Y.H).trace()
        f, q = ((Y*X).H*(Y*X)).trace(), abs((Y*X).trace())**2
        D = sum((m.H*m).trace() for m in W)
        U = sum(abs(m.trace())**2 for m in W)
        assert expand(D-(2*d-b)) == expand(U-(2*f-q)) == 0
        # (1-P_colour)(1-P_spin) is four times an orthogonal projector.
        Z = Y.H
        vv = sum(abs(X[i,a]*Z[j,b0] - X[j,a]*Z[i,b0]
                     - X[i,b0]*Z[j,a] + X[j,b0]*Z[i,a])**2
                 for i in range(n) for j in range(n)
                 for a in range(2) for b0 in range(2)) / 4
        assert expand(vv - (d-b-f+q)) == 0


def pfaffian(M):
    """Exact alternating elimination on the small trace and mixed block."""
    assert M == -M.T
    result = 1
    while M.rows:
        j = next((k for k in range(1,M.rows) if M[0,k] != 0), None)
        if j is None:
            return 0
        if j != 1:
            M.row_swap(1,j)
            M.col_swap(1,j)
            result = -result
        pivot = M[0,1]
        result *= pivot
        B = M[:2,2:]
        M = (M[2:,2:] - B.T*eps*B/pivot).applyfunc(expand)
    return expand(result)


def check_trace():
    a,b,c,d = symbols("a b c d")
    G = Matrix([[a,b],[c,d]])
    spin = G*eps+(G*eps).T
    T = [(m.T*G).trace() for m in pauli]
    assert expand(spin.det()+sum(t**2 for t in T)) == 0
    assert expand(sum((m.T*G*m.T*G).trace() for m in pauli)
                  - G.trace()**2 - 2*G.det()) == 0
    S = diag(eps, eps)
    assert expand(kron(spin,S).det() - spin.det()**4) == 0
    # Fix arbitrary nonzero coupling units. The mixed Schur complement is
    # proportional to Sym(G eps) tensor S^{-1}. Compare the full Pfaffian.
    ratios = set()
    for n in (1,2,4):
        for m in (1,-2,3*I):
            for seed in (0,1,2):
                W = zeros(n,2)
                W[0,seed%2] = 2
                if seed == 2:
                    W[0,1] = I
                    W[-1,0] = 3-I
                gram = W.H*W
                B = kron(W.H,eye(4)).row_join(kron((W*eps).T,eye(4)))
                M = kron(eye(n),m*S)
                A = zeros(4*n).row_join(M).col_join((-M.T).row_join(zeros(4*n)))
                K = zeros(8).row_join(B).col_join((-B.T).row_join(A))
                t2 = sum((mat.T*gram).trace()**2 for mat in pauli).expand()
                value = pfaffian(K)
                assert value != 0
                ratios.add(simplify(value/(m**(4*n-4)*t2**2)))
    assert ratios == {1}, ratios


def check_spectrum():
    base = [kron(sx,eye(2))/2, -kron(sy,eye(2))/2,
            kron(eye(2),sx)/2, -kron(eye(2),sy)/2]
    x,y = symbols("x y")
    P = moments([x*m for m in base[:3]] + [y*base[3]])
    assert P[:2] == [zeros(4),zeros(4)]
    assert (P[2] - x**2*kron(sz,eye(2)) - x*y*kron(eye(2),sz)).expand() == zeros(4)
    c,s = symbols("c s", real=True)
    assert (P[2].expand().subs({x**2:c-I*s,x*y:c+I*s})
            == diag(2*c,-2*I*s,2*I*s,-2*c))
    assert expand((P[2]**2).trace() - 4*(x**4 + x**2*y**2)) == 0
    # spin 3/2 in a nonorthogonal rational basis, similar to the unitary one.
    Jp, Jm = zeros(4), zeros(4)
    for j in range(1,4):
        Jp[j-1,j], Jm[j,j-1] = j, 4-j
    J = [(Jp+Jm)/2,(Jp-Jm)/(2*I),diag(3,1,-1,-3)/2]
    assert bracket(J[0],J[1]) == I*J[2]
    # Include the trace in End(C^4) and test that it supplies exactly two zeros.
    D = sum((kron(mat,kron(j,eye(4))-kron(eye(4),j.T))
             for mat,j in zip(pauli,J)),zeros(32))
    lam = symbols("lam")
    expected = lam**2
    for l in [1,2,3]:
        expected *= (lam-l)**(2*l+2)*(lam+l+1)**(2*l)
    assert D.charpoly(lam).as_expr() == expected.expand()


def check_circles():
    # Use the full quartic on the two normal slices with a radial squared
    # variable for the occupied component, and inspect its complete 2-jet.
    c,s,r,b = symbols("c s r b",real=True)
    coeffs = [8*c,4*c,8*c,8*c+4*I*s,8*c-4*I*s,4*c+4*I*s,4*c-4*I*s]
    lam = [2*c,-2*I*s,2*I*s,-2*c]
    for j0,t0 in [(0,1),(3,0)]:
        # Split the row norm and use det(z^dag z)=sum |2 by 2 minor|^2.
        linear = [2*lam[j]*(-1)**t for j in range(4) for t in range(2)]
        assert linear[j0*2+t0] == -4*c
        assert expand((2*c+b)**2 - 4*c*(2*c+b)) == b**2 - 4*c**2
        coeff = []
        for j in range(4):
            for t in range(2):
                if (j,t) == (j0,t0):
                    continue
                z = zeros(4,2)
                z[j0,t0], z[j,t] = r, b
                G = z.H*z
                F = G.trace()**2 + 2*G.det() + linear[j*2+t]*b**2 - 4*c*r**2
                coeff.append(F.expand().coeff(b,2).subs(r**2,2*c))
        assert sorted(map(str,coeff)) == sorted(map(str,coeffs))
    delta = 2*c**2-1
    assert expand(4*c**2 - 8*delta - (2-6*delta)) == 0
    assert (8*15+8*16+8*4)//2 == 140
    assert 8-15+4*15-12+4 == 45 and 70+2-500 < 52-12*30


if __name__ == "__main__":
    for check in [check_planes, check_trace, check_spectrum, check_circles]:
        check()
        print(check.__name__, "OK")
