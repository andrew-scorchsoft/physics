"""Replay P49 with exact characteristic polynomials. Requires SymPy 1.14."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

Q = s.Rational
h = Q(1, 10000)
z = s.Symbol("z")


def pencil(x, a):
    """Cofactor residue of the resolvent in the non-orthogonal hidden basis."""
    x = s.Matrix(x)
    n, X = len(x), min(x)
    y, d, u = a*x, 1/a - 1, s.ones(n, 1)
    T = 2*n*d - d**2 * sum(y)/X
    root = s.sqrt(T**2 + 4*d**2*(sum(y)*sum(1/yi for yi in y) - n**2))
    t = (root-T)/2
    G = t*s.eye(n) + d*u*u.T
    K = t*s.diag(*y) + d*(u*y.T + y*u.T)
    field = s.QQ.algebraic_field(root)

    def char(A, B):
        # det(zB-A)/det(B). B is the Gram matrix.
        def mat(M):
            return DomainMatrix.from_list_sympy(*M.shape, M.tolist()).convert_to(field)
        cc = mat(B).inv().matmul(mat(A)).charpoly()
        return s.Poly.from_list([field.to_sympy(c) for c in cc], z, extension=root)

    numerator = char(K, G)
    weights = []
    for xi, yi in zip(x, y):
        H = s.Matrix([[s.Matrix([[xi]]), d*y.T], [d*y, K]])
        denominator = char(H, s.diag(1, G))
        # All roots are real by the positive metric. Alternation precludes
        # a negative eigenvalue by evaluating at every strictly negative z.
        assert all(((-1)**i*c).is_nonnegative for i, c in enumerate(denominator.all_coeffs()))
        if xi == X:
            assert denominator.eval(0) == 0
        c = denominator.shift(yi).all_coeffs()[::-1]
        assert c[0] == 0
        # Linear term dominates all higher terms even at the band edges.
        assert abs(c[1]) > sum(abs(c[k])*h**(k-1) for k in range(2, len(c)))
        # Since the clock basis vector has norm one, its resolvent is
        # numerator / denominator. The pole is simple by the inequality.
        weight = s.cancel(numerator.eval(yi)/c[1], extension=root)
        assert s.simplify(weight*(1+d+t)-1) == 0
        weights.append(weight)
    if n == 3:
        assert all(Q(710, 1000) < w < Q(713, 1000) for w in weights)
    print(n, "settings, one line per band, common weight", s.N(weights[0], 16))


def exclusion():
    # Use the full energy matrix at the hypothesised minimum weight.
    # Perturb each entry independently, then test a rational direction.
    X, a, p = 1, Q(4, 5), Q(18, 25)
    x = s.Matrix([1, 2, 4])
    y = a*x
    C, error = s.ones(4)*X, s.zeros(4)
    for i in range(3):
        C[0,i+1] = C[i+1,0] = X + y[i] - x[i]
        error[0,i+1] = error[i+1,0] = h
        C[i+1,i+1] = X + y[i]/p - x[i]
        error[i+1,i+1] = h/p
        for j in range(i):
            # Residual norms <= h/sqrt(p) give overlap error at most
            # 2h/(p*gap). Using the larger energy gives a looser bound.
            error[i+1,j+1] = error[j+1,i+1] = h/p*(1+2*y[i]/(y[i]-y[j]))
    v = C.inv()[:, -1]
    u = v.applyfunc(abs)
    bound = (v.T*C*v + u.T*error*u)[0]
    print("v =", list(v), "quadratic upper bound", bound)
    assert bound < 0


if __name__ == "__main__":
    pencil([1, 2, 4], Q(4, 5))
    pencil([1, Q(5, 4), 2, 3, 5], Q(3, 4))
    pencil(range(2, 10), Q(9, 10))
    exclusion()
