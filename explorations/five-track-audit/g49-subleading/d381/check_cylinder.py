"""Separated BPS mixed cylinder and labelled soft pole, in string units.

Run with python3 -B check_cylinder.py (requires SymPy).
Finite coefficient tests supplement the all-level theta identity.
No FI prescription, integration cycle or D3 four-photon result enters.
"""
from math import comb
import sympy as sp


def multiply_modes(sign, order):
    """Product (1 + sign*q**n)**4 modulo q**(order+1)."""
    v = [1] + [0] * order
    for n in range(1, order + 1):
        for j in range(order, n - 1, -1):
            v[j] += sum(sign**r * comb(4, r) * v[j - n*r]
                        for r in range(1, min(4, j//n) + 1))
    return v


def check_trace(order):
    # q=e^(-pi t); d_j=t arctan(f_j), j=1,2.
    # Truncate at d_j^2 and d_1*d_2. NS+ and R have identical undisturbed
    # product A. Their twisted factors occur on even and odd modes respectively.
    # Each shifted pair contributes (1+x)^2 + 4 d_j^2 x + O(d_j^4).
    # NS- starts at -2*d_1*d_2 times B. The boson denominator at zero is B.
    A, B = [multiply_modes(sign, order) for sign in (1, -1)]
    L = [1] + [0] * order
    for n in range(1, order + 1):
        for r in range(1, order//n + 1):
            L[n*r] += 8 * (-1)**(n + r - 1) * r
    # L = 1 + 8 sum_n (-1)^n q^n / (1 + q^n)^2
    #   = theta_4(q)^4 by Jacobi's four-square identity.
    # Check the latter by literal signed counts of four squares.
    theta4 = [1] + [0] * order
    for _ in range(4):
        new = theta4.copy()
        for n in range(1, order + 1):
            if n*n > order:
                break
            for j in range(n*n, order + 1):
                new[j] += 2 * (-1)**n * theta4[j - n*n]
        theta4 = new
    assert L == theta4
    assert [sum(A[j]*L[i-j] for j in range(i+1))
            for i in range(order+1)] == B
    print(f'NS/R quadratic trace verified through q^{order}: (d1-d2)^2.')


def check_coefficients():
    alpha, g, k, r, t = sp.symbols('alpha g_B k r t', positive=True)
    c1, c2 = sp.symbols('Fc12 Fc34', real=True)
    pi = sp.pi
    # Given the D3 DBI tension, derive the canonical field rescaling.
    T3 = 1/((2*pi)**3 * g * alpha**2)
    gYM = 1/sp.sqrt(T3*(2*pi*alpha)**2)
    assert sp.simplify(gYM**2 - 2*pi*g) == 0
    gs = 16*pi**sp.Rational(5, 2) * alpha**2 * g
    # SWY (3.7), (A.32-35).
    D = 2**(-sp.Rational(3, 2))*pi**(-sp.Rational(3, 4))*sp.sqrt(gs)
    assert sp.simplify(D - alpha*gYM) == 0
    f1, f2 = [2*pi*alpha*gYM*c for c in (c1, c2)]
    active = (c1-c2)**2
    h, eps = r**2/(4*pi**2*alpha), (f1-f2)/(2*pi)
    assert sp.simplify(eps - D*(c1-c2)) == 0
    # One Chan-Paton trace k, two orientations and annulus measure dt/(2t).
    opened = sp.integrate(2*k*sp.exp(-2*pi*t*h)*(2*pi*t*eps)**2/(2*t),
                          (t, 0, sp.oo))
    assert sp.simplify(opened - k*eps**2/h**2) == 0
    # Independent smeared supergravity probe, hep-th/9705120 (2.9-11).
    b = sp.symbols('b')
    a1, a2 = b*f1, b*f2
    root = sp.sqrt((1+a1**2)*(1+a2**2))
    V = 2*k*(2*pi*alpha)**2/r**4 * (
        root*(1/(2*(1+a1**2)) + 1/(2*(1+a2**2)) - 1) + a1*a2)
    log_probe = -V.diff(b, 2).subs(b, 0)/2
    assert sp.simplify(log_probe - opened) == 0
    # Closed exchange with normal propagator obtained by integrating G10.
    rho = sp.symbols('rho', positive=True)
    G10 = sp.gamma(4)/(4*pi**5*(r**2+rho**2)**4)
    G6 = sp.integrate(2*pi**2*rho**3*G10, (rho, 0, sp.oo))
    assert sp.simplify(G6 - 1/(4*pi**3*r**4)) == 0
    kappa = sp.sqrt((2*pi)**7 * alpha**4 * g**2/2)
    Fsq, Fstar = 2*(c1**2+c2**2), 4*c1*c2
    closed = 2*kappa**2 * (2*pi*k/g) * G6 * (Fsq - Fstar)/4
    assert sp.simplify(opened - closed) == 0
    assert sp.simplify(closed - 32*pi**5*k*g*alpha**4*active/r**4) == 0
    # Holomorphic scalar emission per leading R^4, 2205.00609 (3.9), (B.2).
    tau = sp.symbols('tau')
    leading = sp.exp(2*pi*sp.I*k*tau)
    soft = sp.simplify(-2*sp.I*kappa*(sp.I/g)*leading.diff(tau)/leading)
    assert sp.simplify(soft - 4*pi*sp.I*k*kappa/g) == 0
    # D3 labelled two-photon vertex, conjugate complex scalar,
    # after stripping F_1(active).F_2(active) with no 1/2.
    pole = sp.simplify(soft * (-sp.I*kappa))
    assert sp.simplify(pole - 2*closed/G6/active) == 0
    assert sp.simplify(pole - 256*pi**8*k*g*alpha**4) == 0
    print('Unlabelled log Z / (Fc_active)^2:', sp.factor(closed/active))
    print('Labelled soft pole / (F1.F2 * leading pure R^4):', pole)


def check_kinematics():
    E, H, L = sp.symbols('E H L', positive=True)
    # Real for 0 < L < H-E. The pole L=E lies in that interval if H>2E.
    eye = sp.eye(10)
    time, x, y, z, a, b, n = [eye[:, i] for i in (0, 1, 2, 3, 4, 5, 9)]
    u, w = (x+a)/sp.sqrt(2), (x+y+b)/sp.sqrt(3)
    metric = sp.diag(-1, *([1]*9))

    def dot(p, q):
        return sp.simplify((p.T*metric*q)[0])

    p1, p2 = E*(time+x), E*(time-x)
    e1, e2 = (y+sp.I*z)/sp.sqrt(2), (y-sp.I*z)/sp.sqrt(2)
    K1, K2 = -H*time+H*u, -H*time-H*u
    K3, K4 = [(H-E)*time + L*n + sign*sp.sqrt((H-E)**2-L**2)*w
              for sign in (1, -1)]
    assert all(dot(p, p) == 0 for p in (p1, p2, K1, K2, K3, K4))
    assert all(dot(p, e) == 0 for p, e in ((p1, e1), (p2, e2)))
    P = K1+K2+K3+K4
    assert P+p1+p2 == 2*L*n
    assert sp.simplify(dot(P, P)-4*(L**2-E**2)) == 0
    assert dot(p1+p2, p1+p2) == -4*E**2

    def field(p, e):
        return sp.I*(p*e.T-e*p.T)

    F1, F2 = field(p1, e1), field(p2, e2)
    # Both outgoing waves of the same helicity. Electric/magnetic ratio
    # convention uses contravariant components with epsilon_123=1.
    for F in (F1, F2):
        for i, j, l in ((1,2,3), (2,3,1), (3,1,2)):
            assert sp.simplify(F[j,l] + sp.I*F[0,i]) == 0
    assert sp.simplify(sp.trace(F1.T*metric*F2*metric) - 4*E**2) == 0
    print('On-shell witness: P^2=4(L^2-E^2), F1.F2=4E^2 before E goes soft.')


if __name__ == '__main__':
    check_trace(256)
    check_coefficients()
    check_kinematics()
