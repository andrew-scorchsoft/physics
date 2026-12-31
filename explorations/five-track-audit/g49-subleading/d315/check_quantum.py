"""Odd-frame, source and projected measure checks. Python 3 and SymPy."""
from collections import Counter
from itertools import combinations, product, permutations
import sympy as s


class Exterior(dict):
    """Left exterior derivatives, bit i = generator i, ordered from 0 to 8."""
    def __init__(self, entries=0):
        if isinstance(entries, dict):
            for i, x in entries.items():
                a = s.expand(x)
                if a != 0:
                    self[i] = a
        elif entries != 0:
            self[0] = s.sympify(entries)

    def __add__(self, other):
        result = dict(self)
        for i, x in Exterior(other).items():
            result[i] = result.get(i, 0) + x
        return Exterior(result)

    __radd__ = __add__

    def __neg__(self):
        return Exterior({i: -x for i, x in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        result = {}
        for i, x in self.items():
            for j, z in Exterior(other).items():
                if i & j:
                    continue
                count = sum((j & ((1 << k) - 1)).bit_count()
                            for k in range(i.bit_length()) if i & (1 << k))
                result[i | j] = result.get(i | j, 0) + (-1)**count*x*z
        return Exterior(result)

    __rmul__ = __mul__

    def d(self, i):
        return Exterior({m ^ (1 << i): (-1)**((m % (1 << i)).bit_count())*x
                         for m, x in self.items() if m & (1 << i)})

    def dy(self):
        return Exterior({m: s.diff(x, y) for m, x in self.items()})


I = range(8)
t = [Exterior({1 << i: 1}) for i in I]
psi = Exterior({256: 1})
top = s.prod(t)
assert top == {255: 1}
y, j, k, a = s.symbols("y j k a")
one = Exterior(1)


def mat(f):
    return [[f(i, h) for h in I] for i in I]


def inverse_logdet(B):
    I = range(len(B))

    def mat(f):
        return [[f(i, h) for h in I] for i in I]

    eye = mat(lambda i, h: Exterior(int(i == h)))
    N = mat(lambda i, h: B[i][h] - eye[i][h])
    for row in N:
        assert all(0 not in item for item in row)
    C, power, ld = eye, eye, Exterior()
    for p in range(1, 6):  # nine odd variables, degree at least two
        power = mat(lambda i, h: sum((power[i][l]*N[l][h] for l in I), Exterior()))
        C = mat(lambda i, h: C[i][h] + (-1)**p*power[i][h])
        ld += s.Rational((-1)**(p+1), p)*sum(power[l][l] for l in I)
    assert not any(any(row) for row in power)
    return C, ld


def theta(z):
    return [t[0]*(1 + 2*y*t[2]*t[3] - 3*y*t[1]*z), *t[1:]]


def frame(failure):
    # Density in t-coordinates (including the forward Jacobian) is exp(logmu).
    th = theta(psi)
    logmu = (a*y*top + 2*t[0]*t[4]) if failure else Exterior()

    def R(i, f):
        return f.d(i) + (k*y*t[0]*t[2]*f.d(1) if failure and i == 1 else Exterior())

    B = mat(lambda i, h: R(i, th[h]))
    C, ld = inverse_logdet(B)
    curvature = 0
    for i in I:
        def U(f):
            return sum(C[i][b]*R(b, f) for b in I)
        du = sum(U(t[l]).d(l) for l in I) + U(logmu)
        dr = [sum(R(b, t[l]).d(l) for l in I) + R(b, logmu) for b in I]
        err = Exterior()
        for c in I:
            if not C[i][c]:
                continue
            for b in I:
                for d in I:
                    if C[d][b]:
                        err += C[i][c]*C[d][b]*(R(b, B[c][d])+R(c, B[b][d]))
        assert du - U(ld) == sum(C[i][b]*dr[b] for b in I) - err
        curvature += bool(err)
        if not failure and i == 2:
            assert du  # omission of inverse determinant breaks divergence
    return curvature


def jac(z, joint=False):
    # Left derivatives, y even. Correct for variation of t at fixed theta.
    th = theta(z)
    xx = y*one + 5*y**2*top + 7*y*t[1]*z
    if joint:
        th.append(psi + j*(t[0] - th[0]))  # unit target shear
    I = range(len(th))
    C, ld = inverse_logdet([[th[h].d(i) for h in I] for i in I])
    num = xx.dy() - sum(th[b].dy()*C[b][i]*xx.d(i) for b in I for i in I)
    return num*(one - ld + ld*ld*s.Rational(1, 2))  # degree >4 vanishes in ld powers


def move(f):
    # psi_out=psi_in+t_0 j, so psi_in=psi_out-t_0 j
    return f - t[0]*j*f.d(8)


def source_test():
    assert jac(psi - t[0]*j) == move(jac(psi, joint=True))
    assert jac(psi) != jac(psi, joint=True)  # fixed input is not fixed output
    assert jac(psi)[255] == 10*y
    # Compensating density is inverse; top term is not zero in isolation.
    x = jac(psi, joint=True) - 1
    assert x*x*x*x == {}
    inv = one - x + x*x - x*x*x
    assert jac(psi, joint=True)*inv == one and inv[255] == -10*y
    assert jac(psi-t[0]*j)*move(inv) == one


def spin_test():
    # SU(4) singlet extraction by multiplying by the Weyl denominator.
    # Each of four flavours can occupy +/- spin weight once.
    chars = [Counter() for _ in range(9)]
    fermions = [(f, m) for f in range(4) for m in [-1, 1]]
    for p in range(9):
        for occ in combinations(fermions, p):
            c = [sum(f == i for f, m in occ) for i in range(4)]
            terms = Counter({tuple(c): 1})
            for i, h in combinations(range(4), 2):
                for v, n in list(terms.items()):
                    w = list(v)
                    w[i] -= 1
                    w[h] += 1
                    terms[tuple(w)] -= n
            chars[p][sum(m for f, m in occ)] += sum(n for v, n in terms.items()
                                                     if len(set(v)) == 1)
    result = {p: sorted((+ch).elements()) for p, ch in enumerate(chars) if +ch}
    assert result == {0: [0], 4: [-4, -2, 0, 2, 4], 8: [0]}
    return result



def isolated_test():
    # D5 in doubled weight coordinates. Positive half-spin and sign changes
    # of even parity use the same list of 16 signs. rho=(4,3,2,1,0).
    signs = [v for v in product((-1, 1), repeat=5) if v.count(-1) % 2 == 0]
    rho = (4, 3, 2, 1, 0)
    shifts = []
    for p in permutations(range(5)):
        parity = (-1)**sum(a > b for a, b in combinations(p, 2))
        for e in signs:
            shifts.append((parity, tuple(2*(rho[i]-e[i]*rho[p[i]]) for i in range(5))))
    out = {}
    for degree in (2, 4, 6, 8):
        weights = Counter(tuple(sum(axis) for axis in zip(*group))
                          for group in combinations(signs, degree))
        out[degree] = [sum(sign*weights[(v[0]+2*l, *v[1:])] for sign, v in shifts)
                       for l in range(degree//2+1)]
    assert out == {2: [0, 0], 4: [0, 0, 0], 6: [0, 0, 0, 0], 8: [0, 0, 0, 0, 1]}
    return out

def rank_test():
    # X0 c dc exp(-3phi/2) S*: compute the order-zero powers separately.
    u, v, z, x = s.symbols('u v z x')
    assert s.diff(u**3/u**2, u).subs(u, 0) == 1
    assert (u**3/u**2).subs(u, 0) == 0
    # c(z)c(v)c(x), bosons plus spin two-point, eta/xi.
    bc = (z-v)*(z-x)*(v-x)
    combined = 1/(z-v)/(z-x)*(v-x)
    assert s.cancel(bc * combined / (v-x)**2) == 1
    # Convention: reflected right-moving current gives -i on DD, +i on
    # undotted D3. Relative volume chirality is built from four gamma matrices.
    pauli = [s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -s.I], [s.I, 0]]), s.diag(1, -1)]
    g = [s.kronecker_product(pauli[0], p) for p in pauli]
    g.append(s.kronecker_product(pauli[1], s.eye(2)))
    vol = s.kronecker_product(s.prod(g), s.eye(4))
    assert vol**2 == s.eye(16) and s.trace(vol) == 0
    undot = (s.eye(16) - vol)/2
    assert undot.rank() == 8
    # Q^+ = Q_L+i Q_R, Q^- = Q_L-i Q_R. DD Q^- preserved -> R=-i L.
    dd, d3 = -s.I*s.eye(16), -s.I*vol
    assert (s.eye(16) - s.I*dd).is_zero_matrix
    assert ((s.eye(16) + s.I*d3)*undot).is_zero_matrix
    assert ((s.eye(16) + s.I*dd)*undot).rank() == 8


if __name__ == "__main__":
    assert frame(False) == 0
    count = frame(True)
    assert count > 0
    print("odd frames: inverse determinant and defect identity pass;",
          count, "nonzero closure contractions")
    source_test()
    print("fixed physical source Jacobian: pass; +10y and -10y cancel")
    print("SU(4) singlets by degree and twice left weight:", spin_test())
    print("Spin(10) scalar disk traceless harmonics:", isolated_test())
    rank_test()
    print("PCO exponent, disk position cancellation and conditional rank 8: pass")
