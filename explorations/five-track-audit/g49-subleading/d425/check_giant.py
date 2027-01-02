"""D425. U(N) giant, fixed-coupling reduction and weak terms. Run with Python 3 and SymPy."""
from math import comb
import sympy as sp

A, B, d = sp.symbols("A B d")


def formula(n):
    # Derive the two coefficients from the finite polynomial sum.
    q = A * B / (A + B)**2
    angular = sum(comb(n, j) * comb(2*j, j) * (-q)**j for j in range(n+1))
    tail = 2 * sum(A**j * B**(n+1-j) for j in range(n+2)) / (A+B)**(n+1)
    giant = 1 + angular - tail
    two = giant.subs({A: 1+d, B: 2-2*d})
    return -2*giant.subs({A: 1, B: 1}), (two.diff(d)-3*two).subs(d, 0)


def derive_self():
    # Full unequal-epsilon factors (B.1). m2 denotes m squared.
    m2, z = sp.symbols("m2 z")

    def weight(E):
        return ((E-1)**2+m2)/(E*(E-2))

    results = []
    for entries in [[1-d], [1-d, 2-2*d], [1-d, -2*d]]:
        full = sp.prod(weight(E) for E in entries)
        assert sp.limit(full.subs(m2, 0), d, 0) == 0
        w = 2*full.diff(m2).subs(m2, 0)
        residue = sp.limit(d*w, d, 0)
        constant = sp.limit(w-residue/d, d, 0)
        results.append((residue, constant))

    assert results == [(0, -2), (sp.Rational(1, 2), -sp.Rational(3, 2)),
                       (-sp.Rational(1, 2), -sp.Rational(3, 2))]
    for sign in (1, -1):
        other = (weight(z+2)*weight(z+3-sign*d)).subs(m2, 0)
        aa, bb = 1+sign*d, 2-2*sign*d
        trial = (z+aa)*(z+bb)/(z*(z+aa+bb))
        assert sp.cancel((other-trial).subs(d, 0)) == 0
        assert sp.cancel((other-trial).diff(d).subs(d, 0)) == 0
    return results


def raw(n, two, self_terms):
    """No contour. Exact cyclotomic extraction of the column Schur projection."""
    K = sp.QQ.cyclotomic_field(n+1)
    w = K.unit
    xs = [-w**j for j in range(1, n+1)]
    assert all(sum(x**r for x in xs) == (-1)**(r-1)*K.one
               for r in range(1, n+1))
    size = 2*n  # one negative power per other colour
    zero = [K.zero]*size
    one = [K.one] + zero[1:]

    def plus(f, g):
        return [a+b for a, b in zip(f, g)]

    def scale(f, c):
        return [a*c for a in f]

    def mul(f, g):
        h = zero.copy()
        for j, a in enumerate(f):
            if not a:
                continue
            for k, b in enumerate(g[:size-j]):
                if b:
                    h[j+k] += a*b
        return h

    def product(x, y):
        # Value and first derivative, for the confluent transposed shapes.
        f, fp = x
        g, gp = y
        return mul(f, g), plus(mul(fp, g), mul(f, gp))

    def quotient(f, g):
        h = zero.copy()
        for j in range(size):
            h[j] = (f[j]-sum((g[k]*h[j-k] for k in range(1, j+1)), K.zero))/g[0]
        return h

    def cross(x, c, slope):
        # E=c+x*u+slope*d. Only c=2 carries a pole in u.
        p = [K(c), x] + zero[2:]
        numerator = mul(plus(p, scale(one, -1)), plus(p, scale(one, -1)))
        denom = mul(p, plus(p, scale(one, -2)))
        if c == 2:
            assert not slope and not denom[0]
            # denominator degree 2, for n>=2
            return quotient(numerator, denom[1:]+[K.zero]), zero
        der = scale(plus(p, scale(one, -1)), -2*slope)
        return quotient(numerator, denom), quotient(der, mul(denom, denom))

    def dressed(x, boxes):
        # Newton identities for e_n with one universal-character subtraction
        # per box. Keep the transposed shape's own derivative.
        traces = []
        for r in range(1, n+1):
            p = zero.copy()
            p[r] = sum(xj**r for xj in xs)
            dp = zero.copy()
            for start, step in boxes:
                for shift, slope, sign in [(0, 0, -1), (2, 0, -1),
                                           (1, 1, 1), (1, -1, 1)]:
                    c, e = start+shift, step+slope
                    for j in range(r+1):
                        a = sign*comb(r, j)*x**j
                        p[j] += a*c**(r-j)
                        if r > j:
                            dp[j] += a*(r-j)*e*c**(r-j-1)
            traces.append((p, dp))
        polys = [(one, zero)]
        for j in range(1, n+1):
            value, deriv = zero, zero
            for r in range(1, j+1):
                f, fp = product(traces[r-1], polys[j-r])
                value = plus(value, scale(f, (-1)**(r-1)))
                deriv = plus(deriv, scale(fp, (-1)**(r-1)))
            polys.append((scale(value, K.one/K(j)), scale(deriv, K.one/K(j))))
        value, dp = polys[-1]
        value[n] -= K.one  # dressed minus classical determinant
        return value, dp

    terms = [(0, [(0, 0)])] if not two else [
        (1, [(0, 0), (1, -1)]), (2, [(0, 0), (1, 1)])]
    total = K.zero
    for i, x in enumerate(xs):
        for choice, boxes in terms:
            result = dressed(x, boxes)
            for j, xj in enumerate(xs):
                if i != j:
                    result = product(result, cross(x-xj, 2, 0))
                    if two:
                        result = product(result, cross(x-xj, 3, -1 if choice == 1 else 1))
            res, const = [K.from_sympy(v) for v in self_terms[choice]]
            total += const*result[0][-1] + res*result[1][-1]
    return K.to_sympy(total)


def check_contour():
    """Pointwise contour split before any small-variance expansion."""
    z = sp.Symbol("z")
    # Rational shifts after continuation into x/i units.
    for a, b in [(1, 1), (1, 2), (sp.Rational(6, 5), sp.Rational(8, 5))]:
        c = a+b

        def factor(x):
            return (x+a)*(x+b)/(x*(x+c))

        def weight(xs, l):
            return sp.prod(factor(l-x) for x in xs if x != l)

        for n in range(1, 7):
            xs = list(map(sp.Integer, (0, 7, -6, 12, -15, 17)[:n]))
            point = sp.Integer(24)

            def poly(t):
                return sp.prod(t-x for x in xs)

            lhs = 0
            for l in xs:
                dressed = sp.div(poly(z)*(l-z+a)*(l-z+b), (l-z)*(l-z+c), z)[0]
                lhs += weight(xs, l)*dressed.subs(z, point)
            pi = sp.div(poly(z+a)*poly(z+b), poly(z), z)[0]
            ys = xs+[point]
            added = poly(point)*sum(weight(ys, l) for l in ys)
            rhs = (added - poly(point+a)*poly(point+b)/poly(point+c)
                   + pi.subs(z, point-c) - poly(point-a)*poly(point-b)/poly(point-c))
            assert lhs == rhs


def check_rank():
    """Added-particle identity for the Gaussian measure, by symmetrisation."""
    t, variance = sp.symbols("t variance")
    for n in range(1, 7):
        xs = list(map(sp.Integer, (2, 7, -6, 12, -15, 17, -1)[:n+1]))
        total = traceless = 0
        for z in xs:
            others = [x for x in xs if x != z]
            p = sp.Poly(sp.prod(t-x for x in others), t)
            D = sum(p.nth(2*k)*sp.factorial2(2*k-1)*variance**k
                    for k in range(n//2+1))
            mat = sp.Matrix([[sum(sp.factorial(j)*(-variance/2)**k*x**(j-2*k)
                                  / (sp.factorial(k)*sp.factorial(j-2*k))
                                  for k in range(j//2+1)) for j in range(1, n+1)]
                             for x in others])
            vand = sp.prod(x-y for i, x in enumerate(others) for y in others[:i])
            assert sp.expand(mat.det()-(-1)**n*D*vand) == 0
            total += D/p.eval(z)
            # Average over the Gaussian trace. The new polynomial is
            # centred and the independent auxiliary variance increases.
            ps = sp.Poly(sp.prod(t-x+sum(others)/n for x in others), t)
            Ds = sum(ps.nth(2*k)*sp.factorial2(2*k-1)*(variance*(1+sp.S.One/n))**k
                     for k in range(n//2+1))
            traceless += Ds/p.eval(z)
        # Divide the cofactor expansion of the larger Vandermonde by itself.
        assert sp.expand(total) == 1
        assert sp.expand(traceless) == sum((-sp.S.One/n)**j for j in range(n+1))


if __name__ == "__main__":
    check_contour()
    check_rank()
    print("Contour and rank identities pass")
    self_terms = derive_self()
    for n in range(1, 6):
        direct = tuple(raw(n, k == 2, self_terms) for k in (1, 2))
        assert direct == formula(n), (n, direct, formula(n))
        print(n, *direct)
    for n in (20, 100):
        c1, c2 = formula(n)
        print(n, float(c1), float(c2), float(c2/c1))
