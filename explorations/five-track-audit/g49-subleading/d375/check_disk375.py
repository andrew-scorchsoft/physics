"""Reproduce DISK.md tree integrals, cap budgets and colour tests. Use python -B."""
from functools import lru_cache, reduce
from math import comb, factorial
from fractions import Fraction
import mpmath as mp
import sympy as sp
import numpy as np


def integrals():
    x, p, a = sp.symbols("x p a", positive=True)
    R = (1+x)/(2*sp.sqrt(x))
    H = x**a*(1-x)**(-2*a)*((1-sp.sqrt(x))/(1+sp.sqrt(x)))**p
    primitive = H*sp.sqrt(x)/(1-x)
    assert sp.factor(sp.diff(primitive, x)/H - ((1+2*a)*R-p)/(1-x)**2) == 0
    mp.mp.dps = 48
    for p, a in [(mp.mpf('4.9'), mp.mpf('.86')), (mp.mpf('6.4'), mp.mpf('1.35'))]:
        def base(x):
            u = (1-mp.sqrt(x))**2/(1-x)
            return x**a*(1-x)**(-2*a)*u**p
        def central(x):
            return base(x)*((1+2*a)*(1+x)/(2*mp.sqrt(x))-p)/(1-x)**2
        assert abs(mp.quad(central, [0, .5, 1])) < mp.mpf('1e-36')
        exact = 2*4**(-2*a)*mp.beta((1+p)/2-a, 2*a)
        assert abs(mp.quad(lambda x: base(x)/x, [0, .5, 1]) - exact) < mp.mpf('1e-34')
    # Compare real-space current contraction, discrete radial sum, and beta residue.
    raw = 2*mp.quad(lambda t: (mp.log1p(-t)-mp.log1p(t))/t, [0, .5, 1])
    odd = -4*mp.nsum(lambda j: (2*j+1)**-2, [0, mp.inf])
    a = mp.mpf('1e-20')
    slope = mp.diff(lambda p: 2*4**(-2*a)*mp.beta((1+p)/2-a, 2*a)-1/a, 0)
    assert abs(raw-odd) < mp.mpf('1e-43') and abs(slope-odd) < mp.mpf('1e-18')
    assert abs(4*raw+2*mp.pi**2) < mp.mpf('1e-43')
    print("Two-order slope / (alpha' b^2):", mp.nstr(4*raw, 22))


def pictures():
    # Disjoint zero caps at one vertex. Each record is (currents, twists).
    kinds = [(j, w) for w in (0, 1) for j in range(2-w, 9)]

    def slots(j, w):
        return (j-1)//2+w

    @lru_cache(None)
    def children(n, w, lower=0):
        out = [()]
        for i in range(lower, len(kinds)):
            j, v = kinds[i]
            if j <= n and v <= w:
                out.extend(((j, v),)+tail for tail in children(n-j, w-v, i))
        return out

    def budget(n, w, external_ns, parent_r, available):
        seen = 0
        for edges in children(n, w):
            rem = n-sum(j for j, v in edges)
            ns = w-sum(v for j, v in edges)+external_ns+sum(j%2 == 0 for j, v in edges)
            nr = rem+parent_r+sum(j%2 for j, v in edges)
            if ns+nr < 3:
                continue
            assert nr%2 == 0
            local = available-sum(slots(j, v) for j, v in edges)
            assert local == ns+nr//2-2 >= 0, (n, w, edges, local)
            seen += 1
        return seen

    count = 0
    for n, w in kinds:
        count += budget(n, w, 1-n%2, n%2, slots(n, w)-n%2)
    for n in (2, 4, 6, 8):
        count += budget(n, 2, 0, 0, n//2)
    for r in (0, 4, 8):
        count += budget(r, 2, 2, 0, 2+r//2)
        m = min(4, r)
        assert Fraction(comb(r, m), factorial(r)*2**r) == Fraction(
            1, (factorial(4)*2**4)**(r//4))
    print("Stable local slot budgets including both roots:", count)


def clifford():
    # Crossed waves in five oscillator pairs. Entries are small Gaussian integers.
    eye = np.eye(2, dtype=complex)
    X, Y, Z = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    gamma = np.array([reduce(np.kron, [Z]*j+[m]+[eye]*(4-j))
                      for j in range(5) for m in [X, Y]])
    cg = reduce(np.matmul, gamma[1::2]) @ gamma
    assert (cg.transpose(0, 2, 1) == cg).all()
    broken = [a for a in range(32) if (a >> 3).bit_count() == 1 and a.bit_count()%2 == 0]

    def slash(v):
        return sum(m*x for m, x in zip(gamma, v))

    tops = []
    for s in (-1, 1):
        k = np.array([1, 1j*s]+[0]*8)
        e = np.array([0, 0, 1, -1j*s]+[0]*6)
        plus = e.conj()
        K = slash(k)
        assert not np.any((K@slash(plus))[:, broken])
        states = {0: e}
        for r in range(1, 6):
            terms = {}
            for mask, v in states.items():
                for j, index in enumerate(broken):
                    if mask & (1 << j):
                        continue
                    y = (K@slash(v))[:, index] if r%2 else cg[:, index]@v
                    key = mask | (1 << j)
                    sign = (-1)**((mask % (1 << j)).bit_count())
                    terms[key] = terms.get(key, 0) + sign*y
            states = {m: v for m, v in terms.items() if np.any(v)}
            for v in states.values():
                assert not np.any(K@v if r%2 else k@v)
            if r == 4:
                # Subtract the longitudinal representative. Do not count it as a new wave.
                transverse = {m: v-v[0]*k for m, v in states.items()}
                physical = [m for m, v in transverse.items() if np.any(v)]
                assert len(physical) == 1
                mask = physical[0]
                assert (transverse[mask] == factorial(4)*16*plus).all()
                assert len(states) > 1
                tops.append(mask)
        assert not states
    assert tops[0] & tops[1] == 0 and tops[0] | tops[1] == 255
    print("Fourth-action masks", tops, "with nonzero longitudinal terms, fifth action zero")


def colour():
    I = sp.I
    tau = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.diag(1, -1)]
    v = [(1, I, 0), (1, -I, 0)]
    N = [sum((a*t for a, t in zip(z, tau)), sp.zeros(2)) for z in v]
    b = [sp.Matrix([1+I, 2]), sp.Matrix([3, 2-I])]
    w = b[0].col_join(b[1])

    def word(M):
        return sum((M[i, j]*b[j]*b[i].H for i in range(2) for j in range(2)),
                   sp.zeros(2)).applyfunc(sp.expand)

    U = (w.H*w)[0].expand()
    orders = [sp.trace(word(N[i]*N[1-i])).expand() for i in range(2)]
    assert orders[0] != orders[1]
    assert sum(orders) == 2*sum(a*b for a, b in zip(*v))*U
    A = [tau[0]+2*tau[2], tau[1]-tau[2]]
    assert A[0]*A[1] != A[1]*A[0]
    # Spectral projectors differentiate each genuine single displacement.
    derivatives = []
    for M, T in zip(N, A):
        h = sp.sqrt(sp.trace(T*T)/2)
        spec = 0
        for sign in (-1, 1):
            P = (sp.eye(2)+sign*T/h)/2
            assert (P*P-P).applyfunc(sp.simplify).is_zero_matrix
            spec += I*sign*h*(w.H*sp.kronecker_product(M, P)*w)[0]
        derivative = I*sp.trace(word(M)*T)
        assert sp.simplify(spec-derivative) == 0
        derivatives.append(derivative.expand())
    two = sp.prod(derivatives).expand()
    merged = -sp.trace(word(N[0])*A[0]*word(N[1])*A[1]).expand()
    assert two != 0 and two != merged
    print("k=2 ordered numerators", orders, "independent displacement product", two,
          "incorrect merged word", merged)


if __name__ == '__main__':
    integrals()
    pictures()
    clifford()
    colour()
