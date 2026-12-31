"""D347 blind radial calculation and conditional amplitude checks. Requires SymPy."""
from itertools import product, combinations

import sympy as s


def equal(a, b=0):
    assert s.simplify(a - b) == 0, (a, b)


def radial():
    # Integrate single-axis Gaussian source derivatives directly as polynomials
    # in radius r and polar cosine u, without the moment recurrence.
    r, u = s.symbols("r u")
    a, b, c, d, e, f, h = s.symbols("a b c d e f h")
    insertions = [a*r**3 + b*r + c/r, (d*r + e/r)*r*u, f*r + h*r*u**2]

    def integral(poly):
        result = 0
        for (i, j), coeff in s.Poly(s.expand(r**2 * poly), r, u).terms():
            if j % 2 == 0:
                result += coeff * 2**s.Rational(i-1, 2) * s.gamma(s.Rational(i+1, 2)) / (j+1)
        return s.expand(result)

    def relative(n):
        corr = sum(s.ff(n, k)*(r*u)**(n-k)*v for k, v in enumerate(insertions) if k <= n)
        return s.expand(integral(corr)/integral((r*u)**n))

    x0, x2, x4, x6 = (relative(n) for n in (0, 2, 4, 6))
    rho = s.sqrt(2/s.pi)
    cubic = a+d+f+h
    equal(15*x4-24*x2+8*x0, 64*rho*cubic)
    equal(3*x2/rho/2*3 - x0/rho - 3*x4/rho*15/8 + x6/rho*35/16)
    # Changing only a lower calibration can leave a nonzero target.
    example = {a: 0, b: -1/(2*rho), c: 0, d: 0, e: 1/rho, f: 0, h: 0}
    equal(x0.subs(example), -1)
    equal(x2.subs(example), 0)
    equal(x4.subs(example), s.Rational(8, 15))

    A, B, C, D, E, F = s.symbols("A B C D E F")
    rt = s.sqrt(2)
    units = {a: B/(2*rt), b: A/rt, c: rt*F, d: C/rt, e: rt*D, f: rt*E, h: 0}
    m = [s.gamma(n+2)/s.gamma(n+s.Rational(3, 2)) for n in range(3)]
    p = B+2*C+4*E
    equal(2*rt*cubic.subs(units), p)
    eps = s.symbols("e0:3")
    obs = []
    for n, val in enumerate((x0, x2, x4)):
        y = s.expand(val.subs(units)/m[n])
        equal((n+1)*(y-A-(n+2)*B-2*n*C), 2*n*D+2*n*(2*n+1)*E+F)
        obs.append(y+eps[n])
    equal(3*obs[2]-4*obs[1]+obs[0], 2*p+3*eps[2]-4*eps[1]+eps[0])
    U, crr, beta = s.symbols("U c_RR beta")
    cb = 2*crr + U/(2*m[0])
    ct = 2*crr-cb
    equal(2*m[0]*ct+U)
    local = {eps[n]: 8*beta-(6+n)*cb for n in range(3)}
    equal((3*obs[2]-4*obs[1]+obs[0]).subs(local), 2*(p-cb))
    print("Gaussian derivatives, independent mismatches and stationary units pass")


def chiral_tests():
    y = s.symbols("y", positive=True)
    trial = s.exp(-2*s.pi*y)/s.sqrt(y)
    equal((s.diff(trial, y, 2)-4*s.pi**2*trial)*y**2/trial, 2*s.pi*y+s.Rational(3, 4))
    # A complex null family with one transverse direction. Choose transverse
    # gamma phases so that the two diagonal chiral Gram blocks are q G.
    j = s.Matrix([[0, 1], [-1, 0]])
    g = s.kronecker_product(j, s.diag(j, j))
    root = ((1+s.I)*s.eye(8)+(1-s.I)*g)/2
    assert (root*root.T).applyfunc(s.simplify) == g

    def blocks(a, b):
        p = a*s.eye(2)+b*j
        k = s.kronecker_product(p, s.eye(4))
        q = s.sqrt(p.det())
        xi = s.sqrt(q)*root
        dot = k.T*root.conjugate()/s.sqrt(q)
        for actual, expected in [(xi*xi.T, q*g), (dot*dot.T, q*g), (xi*dot.T, k)]:
            assert (actual-expected).applyfunc(s.simplify) == s.zeros(8)
        equal(xi.det(), p.det()**2)
        equal(dot.det(), p.det()**2)
        return xi, dot

    def ward(momenta):
        blocks_at_k = [blocks(a, b) for a, b in momenta]
        Q, D = (s.Matrix.hstack(*parts) for parts in zip(*blocks_at_k))
        assert (Q*D.T).applyfunc(s.simplify) == s.zeros(8)
        # One invertible minor suffices for both ranks.
        assert Q[:, :8].det() != 0 and D[:, :8].det() != 0
        return Q.cols-8, [s.simplify(dot.det()) for _, dot in blocks_at_k]

    top, masses = ward([(3, 4), (-3, -4)])
    assert top == 8 < 16 and masses == [625, 625]
    top, masses = ward([(3, 0), (0, 4), (-3, -4)])
    assert top == 16 and masses == [81, 256, 625]
    for masses in (masses, (1, 16, 25)):
        local = [sum(masses)-v for v in masses]
        assert s.Matrix([masses, local]).rank() == 2
        for i, j2 in product(range(3), repeat=2):
            equal(local[i]*masses[j2]-local[j2]*masses[i],
                  sum(masses)*(masses[j2]-masses[i]))
    # The sign-reversed blocks (i xi,-i dot) have opposite transverse Gram
    # blocks and unchanged parallel momentum. The wave u -> -i u fixes xi u.
    xi, dot = blocks(3, 4)
    waves = xi.inv()
    assert (xi*waves).applyfunc(s.simplify) == s.eye(8)
    assert ((s.I*xi)*(-s.I*waves)-s.eye(8)).applyfunc(s.simplify) == s.zeros(8)
    assert ((-s.I*dot)*(-s.I*waves)+dot*waves).applyfunc(s.simplify) == s.zeros(8)
    # A crossed transverse numerator is killed by the same sign average.
    assert sum(i*k for i, k in product((-1, 1), repeat=2)) == 0
    print("Protected Fourier grade, two- and three-bulk Ward tests, spinor signs pass")


def grades():
    # Weight in eighths of g, undotted mode count. For each pure top allow all
    # replacements by lifted modes. Mixed top has minimum weight four.
    pure = [(3*k, 8-k, "pure") for k in range(9)]
    mixed = [(4, k, "mixed") for k in range(9)]
    joined_cost = 8
    for extra, theta, allowed in [(0, 0, {("pure", "mixed"), ("mixed", "pure")}),
                                  (-2, 6, set()), (-4, 8, {("mixed", "mixed")})]:
        def fits(left, right):
            return left[0]+right[0]+extra <= 4 and left[1]+right[1]+theta <= 8
        possibilities = {(l[2], r[2]) for l, r in product(pure+mixed, repeat=2) if fits(l, r)}
        assert possibilities == allowed
        if extra != -4:
            assert joined_cost+extra > 4
    # D3 spin trace: a single gamma on each side of a four-form can only
    # give Clifford ranks 2, 4 or 6, never a trace or pseudoscalar trace.
    ranks = {len({a} ^ {0, 1, 2, 3} ^ {b}) for a, b in product(range(10), repeat=2)}
    assert ranks == {2, 4, 6}
    print("Two-top local weight inventory and D3 RR Clifford ranks pass")


def photon_tests():
    # Two null photons with parallel sum (2,0,0,0), hence sum squared 4.
    # Bulk parallel momenta (-1,+/-a,0,0) have independent transverse completion.
    rows = [(16, 2*(1+a*a)**2) for a in (1, 2)]
    assert s.Matrix(rows).rank() == 2

    # Four bottom photons. Compute Qbar^8 on the symmetric four-scalar seed
    # by substituting theta_i^I = dot_i^a z_a^I in an exterior algebra.
    # epsilon(theta_i theta_i theta_j theta_j) summed over index permutations
    # reduces to 6 choices of a two-subset, each with multiplicity 2! 2!.
    def sign(indices):
        return (-1)**sum(u > v for n, u in enumerate(indices) for v in indices[n+1:])

    def pair(i, j, dots):
        result = {}
        for subset in combinations(range(4), 2):
            order = subset + tuple(k for k in range(4) if k not in subset)
            for components in product(range(2), repeat=4):
                word = tuple(4*a+k for a, k in zip(components, order))
                coeff = 4*sign(order)*sign(word)
                for leg, component in zip((i, i, j, j), components):
                    coeff *= dots[leg][component]
                monomial = tuple(sorted(word))
                result[monomial] = result.get(monomial, 0)+coeff
        return result

    def bracket(i, j, dots):
        return dots[i][0]*dots[j][1]-dots[i][1]*dots[j][0]

    for dots in (((1, 0), (1, 0), (0, 1), (0, 1)),
                 ((2, 1), (1, 3), (2, -1), (3, 5))):
        total = expected = 0
        for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
            left, right = pair(i, j, dots), pair(k, l, dots)
            total += sum(x*y*sign(a+b) for a, x in left.items()
                         for b, y in right.items() if len(set(a+b)) == 8)
            expected += (bracket(i, j, dots)*bracket(k, l, dots))**2
        assert total == 384*expected != 0
    print("Two-photon rejection and allowed four-photon D-term pass")


if __name__ == "__main__":
    radial()
    chiral_tests()
    grades()
    photon_tests()
