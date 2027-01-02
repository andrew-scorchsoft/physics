"""D419 M5.md. Independent algebraic and disk checks, not a string UV model."""
from itertools import combinations
import mpmath as mp
from sympy import Matrix, Poly, expand, eye, symbols

pairs = list(combinations(range(4), 2))


def skew(coords):
    a, b, c, d, e, f = coords
    return Matrix([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])


def dual(N):
    a, b, c, d, e, f = (N[i, j] for i, j in pairs)
    return skew((f, -e, d, c, -b, a))


def pf(N):
    return N[0, 1]*N[2, 3]-N[0, 2]*N[1, 3]+N[0, 3]*N[1, 2]


def algebra():
    N, M = skew(symbols('n0:6')), skew(symbols('m0:6'))
    t = pf(N)
    uv = pf(N+M)-t-pf(M)
    for diff in (dual(N)*N+t*eye(4), N.T*dual(N)*N-t*N,
                 N.T*dual(M)*N-uv*N+t*M):
        assert all(expand(a) == 0 for a in diff)
    assert expand(N.det()-t**2) == 0
    a, b, c, d, e, f, mixed = params = symbols('a b c d e f mixed')
    x, y, u = symbols('t1 t2 u')

    def P(t1, t2):
        return a*t2**2+b*t1*t2+c*t2*u+d*t1**2+e*t1*u+f*u**2

    # N^T dual(S) N = L N - t1*P(t2,t1)*M.
    L = expand(x*P(x, y)+u*P(y, x))
    double = L.subs(x, 0)
    simple = expand(L.coeff(x, 1)-mixed*y**2)
    rows = Poly(double, y, u).coeffs()+Poly(simple, y, u).coeffs()
    system = Matrix(rows).jacobian(params)
    assert system.rank() == 6
    assert system.nullspace() == [Matrix([1, 0, 0, 0, 0, 0, 1])]
    print("Skew identities and conversion constraints passed, one free multiplier.")


# Exterior algebra with odd variables 0..19 external and 20..23 internal.
def add(*forms):
    out = {}
    for form in forms:
        for mask, v in form.items():
            out[mask] = out.get(mask, 0)+v
    return {m: v for m, v in out.items() if v}


def scale(k, form):
    return {m: k*v for m, v in form.items() if k*v}


def wedge(*forms):
    res = {0: 1}
    for f in forms:
        out = {}
        for m, a in res.items():
            for n, b in f.items():
                if m & n:
                    continue
                bits, sign = n, 1
                while bits:
                    bit = bits & -bits
                    bits -= bit
                    if (m//bit).bit_count() % 2:
                        sign *= -1
                out[m | n] = out.get(m | n, 0)+sign*a*b
        res = {m: v for m, v in out.items() if v}
    return res


def vector(offset):
    return [{1 << (offset+i): 1} for i in range(4)]


def linear(*terms):
    return [add(*(scale(k, vec[i]) for k, vec in terms)) for i in range(4)]


def apply(M, vec):
    return [add(*(scale(int(M[i, j]), vec[j]) for j in range(4))) for i in range(4)]


def pair(N, a, b):
    D = dual(N)
    return add(*(scale(int(D[i, j]), wedge(a[i], b[j])) for i, j in pairs))


def exterior():
    # y=4, s=9. Use N(x)=N+xJ: Pf N(x)=4x.
    # M(0) has Pf 36. Its extension preserving Pf 36+4x drops
    # out of the residue because the unsaturated double pole is zero.
    N = skew((2, 0, 0, 0, 0, 0))
    J = skew((0, 4, 2, 0, 0, 2))
    M = skew((1, 2, 4, 5, 1, 18))
    x = symbols('x')
    assert pf(N+x*J) == 4*x and pf(M) == 36
    xi, psi, zeta, chi, theta, eta = map(vector, range(0, 24, 4))
    plus1 = apply(N/2, xi)
    dplus1 = apply(J/2, xi)
    minus1 = linear((2, psi))
    # Unit determinant change of second-leg odd frame absorbs sqrt(-4).
    plus2, minus2 = apply(M, zeta), chi
    plus = linear((1, plus1), (1, plus2), (3, theta))
    minus = linear((1, minus1), (1, minus2))
    # W=x H; differentiate N(x).W^2 as written, without skew reduction.
    W = linear((-3, plus1))
    dW = linear((1, theta), (-3, dplus1))
    assert not pair(N, W, W)
    leading = add(pair(J, W, W), pair(N, dW, W), pair(N, W, dW))
    residue = scale(4, wedge(*plus, *minus, leading))
    # Sew B11 (stripped denominator y*nu=8) to B12 including [p l]^2=36.
    left = wedge(*plus1[:2], *linear((1, minus1), (-2, eta)))
    right = wedge(*linear((1, plus2), (3, theta)), *linear((1, minus2), (2, eta)))
    whole = wedge(left, right)
    sewn = {m & ((1 << 20)-1): 36*v for m, v in whole.items() if m >> 20 == 15}
    assert residue and sewn == scale(8, residue)
    print("Full conversion agrees on", len(residue), "nonzero exterior monomials.")


def disk():
    # Stable quadrature with the v=0 endpoint pole integrated separately.
    mp.mp.dps = 40

    def Q(A, B, C):
        def reg(v):
            return v**(A-1)*((1-v)**B*mp.hyp2f1(C, C, 1, v)-1)
        return 1/A + mp.quad(reg, [0, mp.mpf('0.5'), 1])

    errors = []
    for h in [mp.mpf('0.002'), mp.mpf('0.0002'), mp.mpf('0.00002')]:
        t, w, u = 3*h, 2*h, h
        A, B, C = (t+w+u)/2, -2*w, t-w
        q3, q4 = Q(A, B, C), Q(A, B+1, C+1)
        assert abs(q4-Q(A, -2*t, -C)) < mp.mpf('1e-30')
        errors.append(max(abs((q3-1/A)/h-4*mp.zeta(2)),
                          abs((q4-1/A)/h-6*mp.zeta(2))))
    assert all(b < a/9 for a, b in zip(errors, errors[1:]))
    assert errors[-1] < mp.mpf('0.003')
    print("RR disk slope absolute errors", [mp.nstr(a, 5) for a in errors])


if __name__ == "__main__":
    algebra()
    exterior()
    disk()
