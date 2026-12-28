"""Deterministic cross-checks of the models. Run with Python, mpmath and NumPy."""
from itertools import product
from math import ceil, log, log2, sqrt, sin, exp
import mpmath as mp
import numpy as np


def strip():
    """Solve for the spectrum by two methods. Compare exact and integrated ramps."""
    mp.mp.dps = 45
    z = mp.findroot(lambda w: mp.exp(w)-w-1, 2+7.5j)
    assert abs(z+1+mp.lambertw(-1/mp.e, -2)) < mp.mpf("1e-38")
    for length, answer in [(1, 0), (2, mp.mpf(".5"))]:
        integral = mp.quad(lambda u: 2*(1-u)*mp.exp(z*length*u), [0, 1])
        assert abs(integral-answer) < mp.mpf("1e-38")
    # Renewal density via inclusion-exclusion for the Irwin-Hall convolution,
    # compared with the first conjugate pair in the long-distance expansion.
    # u(t) = sum_{j<=t} (-1)^j exp(t-j) [(t-j)^j/j! + (t-j)^(j-1)/(j-1)!].
    def density(t):
        return sum((-1)**j*mp.exp(t-j)*(
            (t-j)**j/mp.factorial(j) +
            ((t-j)**(j-1)/mp.factorial(j-1) if j else 0))
            for j in range(int(t)+1))
    t = mp.mpf("12.25")
    # Coefficient (-1/z)*(1-e^z)=1 for the density increment.
    residual = abs(density(t)-2-2*mp.re(mp.exp(-t*z)))
    assert residual < mp.mpf("2e-14")
    print("strip", mp.nstr(z, 14), "factor", float(mp.exp(-z.real)),
          "two-pole residual", float(residual))


def stream():
    """Evaluate joint probabilities by matrices, then enumerate compressed records."""
    X = np.array([[0., 1.], [1., 0.]])
    Z = np.diag([1., -1.])
    phi = np.eye(2).flatten()/sqrt(2)
    w = (1+1/sqrt(2))/2
    for x, y in product(range(2), repeat=2):
        A = [Z, X][x]
        B = (Z+(-1)**y*X)/sqrt(2)
        assert abs(phi @ np.kron(A, B) @ phi - (-1)**(x*y)*(2*w-1)) < 1e-14
    assert max(sum((a[x]^a[2+y]) == x*y for x, y in product(range(2), repeat=2))
               for a in product(range(2), repeat=4)) == 3
    n = 4
    for kept in (0, 1, 2, 4):
        laws = {}
        for a in product(range(2), repeat=n):
            for i, b in product(range(n), range(2)):
                key = (a[:kept], i, b)  # relabel b by xy
                laws[key] = laws.get(key, 0.) + (w if b == a[i] else 1-w)/(n*2**n)
        D = sum(p*log2(p*len(laws)) for p in laws.values())
        assert abs(D-kept/n*(1+w*log2(w)+(1-w)*log2(1-w))) < 1e-13
    print("stream 1% errors, lower Tm/n", .98*log2(99),
          "sufficient full trials", ceil(2*log(200)/(w-.75)**2))


def groups():
    """Average all local dephasings directly, bypassing partial trace formula."""
    rng = np.random.default_rng(129)
    bases = [np.eye(2), np.array([[1., 1.], [1., -1.]])/sqrt(2),
             np.array([[1., 1.], [1j, -1j]])/sqrt(2)]
    for j in range(1, 5):
        v = rng.normal(size=2**j)+1j*rng.normal(size=2**j)
        v /= np.linalg.norm(v)
        noisy = np.zeros((2**j, 2**j), complex)
        for axes in product(bases, repeat=j):
            U = np.array([[1.]])
            for axis in axes:
                U = np.kron(U, axis)
            noisy += (U*abs(U.conj().T@v)**2)@U.conj().T/3**j
        bound = sum(2**-min(sum(s), j-sum(s))
                    for s in product(range(2), repeat=j))/3**j
        assert np.linalg.eigvalsh(noisy-bound*np.outer(v, v.conj())).min() > -1e-12
        assert 2**j*bound >= 4/3-1e-12
    print("Pauli comparisons passed for 1 to 4 sites")


def web():
    """An exact two-mode phase check and a family with many small phases."""
    strength = .5
    for n in (1, 2, 4, 8, 16, 32, 64):
        H = np.ones((1, 1))
        while len(H) < n:
            H = np.block([[H, H], [H, -H]])
        O = H/sqrt(n)
        # canonical positions and orthogonally mixed momenta
        C = strength*np.block([[O*0, O], [-O.T, O*0]])
        s = np.linalg.svd(np.expm1(1j*C)/(2*n), compute_uv=False).sum()
        # off-diagonal block with a constant real part, orthogonal imaginary part.
        # The two parts need not commute. Use the reverse triangle as a check.
        assert abs(s-sqrt(n)*sin(strength/sqrt(n))) <= 1-np.cos(strength/sqrt(n))+1e-13
        M = exp(strength)-1
        d = .5*(sqrt(M*M+s)-M)**2
        assert .02 < d < 1-exp(-strength/2)
        if n == 1:
            assert abs(s-2*sin(.25)) < 1e-12
            arrays = ceil(4*log(100)/d)
            assert arrays == 388
            assert max(arrays*strength*1e-4/4, (1-d/4)**arrays) < .01
            gap = (d-strength*.01)/2
            print("two quadratures", s, d, "quiet variance .01, 1% trials",
                  ceil(2*log(100)/gap**2))
        if n == 64:
            print("128 quadratures, max phase", np.abs(C).max(), "floor", d)
    # Paired Weyl expectations in a squeezed Gaussian, analytic vs quadrature.
    for variance in (.125, .5, 2.):
        expectation = mp.quad(lambda x: mp.cos(mp.sqrt(strength)*x) *
                              mp.exp(-x*x/(4*variance)), [-mp.inf, mp.inf])
        expectation /= mp.sqrt(4*mp.pi*variance)
        assert abs(float(expectation)-exp(-strength*variance)) < 1e-13


def dynamic(level, swap=False):
    """Check a nonstationary conserved polynomial against direct ball moments."""
    # Only D_11=(time/4)^2 on the required lab, n=e1, L=1.
    # Exact q mean on the unit four-ball is 1/96.
    count = 4**level
    j = np.arange(count)
    a, b, rev = (np.zeros(count, dtype=int) for _ in range(3))
    for l in reversed(range(level)):
        digit = (j >> (2*l)) % 4
        a, b = 2*a+digit//2, 2*b+digit%2
        rev += digit*4**(level-l-1)
    for l in range(level+1):
        # In each parent, every coarse longitudinal stratum occurs.
        size = 4**(level-l)
        assert np.all(np.sort((rev//4**l).reshape(-1, size), axis=1) == np.arange(size))
    if swap:
        a, b = b, a
    phi = np.pi/2*(a+.5)/2**level
    u = (rev+.5)/count
    def ramp(t, L):
        return (t*t+2*t*L/3+L*L/6)/16
    result = 0.
    m = 2**ceil(level/2)
    for i in range(m):
        t = (2*i+1)/m-1
        r = sqrt(1-t*t)
        length = r*np.cos(phi)
        time = ((2*u-1)*length-t)/sqrt(2)
        box = 2*ramp(time, 2)-.5*(ramp(time, 1)+ramp(time+1, 1))
        endpoints = ramp((length-t)/sqrt(2), 1)-ramp((-length-t)/sqrt(2), 1)
        integrand = 2*length*box-endpoints/sqrt(2)
        result += np.mean(r*r*np.sin(phi)*np.cos(phi)*integrand)*4/m
    return abs(result-1/96)


def cut_recursion():
    """Compare the tilted walk to direct maximisation over all 2^n path cuts."""
    from fractions import Fraction as Q
    for m in range(5):
        table = {d: 2**max(d, 0) for d in range(-m, m+1)}
        for n in range(1, 9):
            table = {d: sum(p * 2**max(0, d+w-m) * table[max(-m, min(m, d+w))]
                            for w, p in [(-1, 2), (1, 1)]) for d in table}
            weights = np.array(list(product([-1, 1], repeat=n)))
            z = (weights+1)//2
            charge = m*np.abs(np.diff(z, axis=1)).sum(axis=1)
            best = (weights@z.T-charge).max(axis=1)
            direct = sum(2**int(n-size+gain) for size, gain in zip(z.sum(axis=1), best))
            assert direct == table[0]
            assert Q(direct, 3**n) >= (1+Q(1, 12*2**m))**n
    print("exact cut sums agree in 40 cases")


def one_history():
    """Check the signed anchor identity and correlated clicks with Pauli probes."""
    from fractions import Fraction as Q
    rows = [[1, -Q(1, 2), -Q(1, 2)], [0, Q(1, 2), -Q(1, 2)]]
    assert all(sum(row) == 0 for row in rows)
    assert [a*a-b*b for a, b in zip(*rows)] == [1, 0, 0]
    assert sum(sum(map(abs, row))**2 for row in rows)/8 == Q(5, 8)
    X = np.array([[0., 1.], [1., 0.]])
    Z = np.diag([1., -1.])
    phi = np.eye(2).flatten()/sqrt(2)
    no = (2*np.eye(2)+X+Z)/4
    correlated = phi @ np.kron(no, no) @ phi
    assert abs(correlated-3/8) < 1e-14
    assert correlated > .25 and np.linalg.eigvalsh(no).max() <= 1-.5/4
    assert (1+2**-6)/2 > (7/8)**6
    print("shared offset cancelled, correlated no-click probability", correlated)


def field_cells():
    """Integrate trace increments for a conserved quadratic pressure in time."""
    # In the cube proof change the time factor first. Integrals in the three
    # spatial variables then drop out because pressure depends only on time.
    # phi is the normalised degree-eight polynomial bump in FIELD.md.
    from numpy.polynomial import Polynomial as P
    z = P([0., 1.])
    raw = (1-4*z*z)**4

    def integrate(poly, lo, hi):
        prim = poly.integ()
        return prim(hi)-prim(lo)

    phi = raw/integrate(raw, -.5, .5)
    parent = (z+.5)**2/16
    for sign in (-1, 1):
        child = ((.5+sign*.25)+.5*z)**2/16
        target = .75*integrate((child-parent)*phi, -.5, .5)
        flux = 0.
        for half in (-1, 1):
            lo, hi = sorted((0, half*.5))
            diff = (2*phi(2*z-sign*.5) if sign == half else P([0.])) - phi
            # S^0_0=-3p/4, H'=child weight minus parent weight.
            flux -= integrate(diff*(-.75*parent), lo, hi)
        assert abs(target-flux) < 1e-12
    print("trace increments agree for both halves")


if __name__ == "__main__":
    strip()
    stream()
    groups()
    web()
    errors = [dynamic(l) for l in (2, 4, 6)]
    print("ball errors", [float(x) for x in errors])
    second = [dynamic(l, True) for l in (2, 4, 6)]
    print("swapped quadrant labels", [float(x) for x in second])
    assert abs(second[-1] - 8.93854646e-5) < 1e-12
    assert errors[-1] < errors[0] and errors[-1] < .0002
    cut_recursion()
    one_history()
    field_cells()
