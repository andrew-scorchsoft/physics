"""Post hoc replay of P74 and SPEED A–B. Run python -B replay.py (no -O).

This checks the need to control odd exchanges in the linear model. It is
separate from the frozen LP test and makes no additional prediction.
"""
import sympy as sp
from mpmath import mp

R = sp.Rational
WINDOWS = [(R(17, 16), R(5, 4)), (R(9, 8), R(2)), (R(5, 4), R(5)), (R(2), R(10))]


def positive(value):
    """Compare rational magnitudes squared to sign a single quadratic surd."""
    c, radical = sp.expand(value).as_coeff_Add()
    square = sp.expand(radical**2)
    assert square.is_Rational
    return c > 0 if c*c > square else radical.as_coeff_Mul()[0] > 0


def even(a, b):
    t = sp.Symbol('t')
    m = (1 + sp.sqrt((2*a-1)*(2*b-1)))/2
    nodes = [a, m, b]
    E = sp.Matrix([2*x-1 for x in nodes])
    signed = sp.diag(1, -1, 1)*E
    P = {j: sp.legendre(j, sp.sqrt(t)) for j in range(0, 25, 2)}
    cols = {j: sp.Matrix([f.subs(t, x).expand() for x in nodes]) for j, f in P.items()}

    # A separating normal from the two active columns, without quadrature.
    W = cols[2].cross(cols[4])
    assert all(map(positive, [W[0], -W[1], W[2]]))
    for j, column in cols.items():
        dot = sp.expand(W.dot(column))
        assert dot == 0 if j in (2, 4) else positive(dot)

    # Solve for two strengths and the radius, retaining common denominator S.
    M = sp.Matrix.hstack(cols[2], cols[4], -signed)
    S = W.dot(signed)
    A, B, d = -M.adjugate()*E
    assert all(map(positive, [S, A, B, d]))
    assert sp.expand(d + W.dot(E)) == 0
    h = (a+b-2*m)/2
    w = a*b-(a+b)/3+R(1, 5)
    assert sp.expand(d*(6*w-h)-S*h) == 0

    # Factor both gaps everywhere on [a,b], with and without a pole.
    for p in (0, R(2, 5)):
        D = p*S*(2*t-1) + (1-p)*(A*P[2]+B*P[4])
        C = (1-p)*35*B/8
        assert sp.expand((S+(1-p)*d)*(2*t-1)-D-C*(t-a)*(b-t)) == 0
        assert sp.expand(D-(S-(1-p)*d)*(2*t-1)-C*(t-m)**2) == 0
    return (d/S).evalf(16)


def signed(alpha, beta, J, quadrature):
    c, h = (alpha+beta)/2, (beta-alpha)/2
    poles = [(c+r)/h for r in (-mp.sqrt(0.5), mp.sqrt(0.5))]

    def pair(x):
        # Real polynomial recurrence for Q + i sqrt(1-x²) H, x=(gamma-c)/h.
        q, s = 2*h*h, 0
        for d in poles:
            u, v = 1+d*x, mp.sqrt(d*d-1)
            q, s = q*u-(1-x*x)*s*v, q*v+s*u
        for _ in range(J-2):
            q, s = -x*q+(1-x*x)*s, -q-x*s
        return q, s

    # Interior extrema from the companion polynomial H, not phase sampling.
    coeff = mp.taylor(lambda x: pair(x)[1], 0, J-1)
    roots = mp.polyroots(coeff[::-1], maxsteps=100)
    xs = [-1, *roots, 1]
    assert len(xs) == J+1 and all(x < y for x, y in zip(xs, xs[1:]))

    # Nine-point Gauss–Legendre integrates all Q*P_j (degree <= 16).
    samples = [(g, w*pair((g-c)/h)[0]/2) for g, w in zip(*quadrature)]
    proj = [(-1)**j*(2*j+1)*mp.fsum(w*mp.legendre(j, g) for g, w in samples)
            for j in range(J+1)]
    assert min(proj) > 0
    delta = 1/(3*proj[0])
    weights = [delta*q for q in proj]
    weights[0] -= mp.mpf(1)/3
    weights[2] += mp.mpf(4)/3
    assert abs(weights[0]) < mp.mpf('1e-55') and min(weights[1:]) > 0

    def error(x, omit=None):
        g = c+h*x
        D = mp.fsum(w*mp.legendre(j, -g) for j, w in enumerate(weights) if j != omit)
        return D/(2*g*g-1)-1

    for k, x in enumerate(xs):
        assert abs(error(x)/delta-(-1)**k) < mp.mpf('1e-55')
    for x in mp.linspace(-1, 1, 2*J+1):
        q, s = pair(x)
        assert abs(q*q+(1-x*x)*s*s-(2*(c+h*x)**2-1)**2) < mp.mpf('1e-55')
    stripped = error(-1, omit=1)
    assert stripped > delta
    return delta, stripped


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    mp.dps = 80
    quad = mp.gauss_quadrature(9, 'legendre')
    for a, b in WINDOWS:
        print(f't=[{a},{b}]  exact even optimum (rounded) {even(a, b)}')
        print(' J    signed optimum    left error after removing only spin 1')
        for J in range(2, 9):
            delta, stripped = signed(mp.sqrt(a), mp.sqrt(b), J, quad)
            print(f' {J}    {mp.nstr(delta, 12):18} {mp.nstr(stripped, 12)}')
