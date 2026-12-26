"""Exact positive-form bound for k >= 20 on both axes of the example.

This file complements finite_k.py. Keep the two files in the same folder.
The argument assumes the master equations and necessary Robin conditions
documented there. Jansen et al., arXiv:1909.04049v2 (3.12)-(3.14).
All positivity certificates below use rational arithmetic on b in [0,1].
The optional pointwise comparison against finite_k.matrix is only a check
of the algebraic transcription, not the proof of positivity.

Notation for the reduced equations in reduced_matrix():
    L=k^2, z=1/q, w=-C_b>0, T=4/Z=q w, p=phi_b>0, l=Z_phi/Z,
    G=(v p)_b, h=b G-2vp, theta=b C q, D=L+theta, P=2-b^2 p^2/2.
    H=U+2b^4/Z with explicit b^4 fixed under field derivatives,
    W0=2v/b^2-v_b/b+z H_{phi phi}/b^2,
    WK=[v (sqrt(1/Z))_b]_b / sqrt(1/Z).

The matrix W is the coefficient in the form integral in db, not in dz.
To obtain the regular entries use v_b=b p^2 v/4-b^2 C, H_phi=b h/z
and JRR's calligraphic D=2 z^2 D. This cancels the explicit UV poles.
In particular the two off-diagonal terms linear at high k have coefficients
-z b sqrt(T) l and -z b sqrt(T). Bound both before estimating the remainders.

For real k>=20 take the matrix deformation Y=-v R, with constant R from
finite_k.robin(k). Since v(0)=1 and v(1)=0 the boundary term cancels and
the form is the integral of

    v |psi_b - R psi|^2 + psi^* [ W - v_b R - v R^2 ] psi.

The bounds proved below give W_ii >= .96 k^2 - (2,2,6)_i, and absolute
off-diagonal upper bounds 17 k+2, 9, 1.3 k+2 for indices 01,02,12.
The absolute row-sum norm of v_b R + v R^2 is <2. Hence the remainder is
positive by strict diagonal dominance, uniformly over the entire tail.
This does not bound 0 < k < 20 and is not a full perturbative stability proof.
"""
from math import comb

import sympy as sp
import numpy as np

from finite_k import b, a, den, gamma, base_C, v, db, profile, matrix

r = sp.Rational


def positive_polynomial(expr):
    """Strict positivity of all Bernstein coefficients implies positivity."""
    poly = sp.Poly(expr, b, domain=sp.QQ)
    n = poly.degree()
    coeffs = [sum(poly.nth(i)*r(comb(j, i), comb(n, i))
                  for i in range(j + 1)) for j in range(n + 1)]
    assert min(coeffs) > 0
    return n


def positive(expr):
    num, denom = sp.fraction(sp.factor(expr))
    if denom.subs(b, 0) < 0:
        num, denom = -num, -denom
    return positive_polynomial(num), positive_polynomial(denom)


def certify_profiles(eps):
    C = base_C + eps*v*b**3
    S = 4*a/den + 4*eps*b**4
    ell = b*S/4
    w = sp.factor(-db(C))
    Uq = sp.factor(2*(b*db(v) - 3*v) - b**4*w/2)

    def dq(x):
        return sp.factor(db(x) + ell*x)

    def hess(x):
        return (dq(dq(x)) - db(S)*dq(x)/(2*S))/S

    W0 = 2*v/b**2 - db(v)/b + (hess(Uq) + 2*b**4*hess(w/4))/b**2
    logK = sp.factor(ell + db(w)/w)  # (log(1/Z))_b = -p l
    WK = v*(db(logK)/2 + logK**2/4) + db(v)*logK/2
    # z=den*exp(-eps*b^6/6) <= den. Thus
    # (z*b*sqrt(T)*l)^2 = z*b^2*(w_b+ell*w)^2/(S*w).
    for name, expr in [
        ("w", w), ("W0+1", W0+1), ("WK+1", WK+1),
        ("10-logK", 10-logK), ("10+logK", 10+logK),
        ("linear coefficient", 17**2*S*w - den*b**2*dq(w)**2),
    ]:
        print(eps, name, "positive Bernstein degrees", positive(expr))


def envelopes():
    # Numbers in this function are upper bounds, except zmin, kmin.
    # q <= 1/[(1-a/2)(1-eps/6)] by exp(x) <= 1/(1-x).
    zmin, q = r(24, 25), r(25, 24)
    dmin = 1 - a/2
    assert 1/(dmin*(1-r(1, 60))) < q
    speed, speed_b = r(21, 20), 6
    C = r(553, 100)
    # C decreases from C0 to gamma, f decreases from 1 to 0.
    assert gamma + 3 < C and q < speed
    p, pb = r(3, 4), r(5, 2)
    assert r(1, 3)**2 < 4*a and 4*a/dmin + r(2, 5) < p**2
    assert (4*a**2/dmin**2 + r(8, 5))/(2*r(1, 3)) < pb
    assert speed*p**2/4 + C < speed_b
    G, h, theta = 8, 10, 6
    assert speed_b*p + speed*pb < G and G + 2*speed*p < h
    assert q*C < theta
    # w=4-3b^2-eps*(b^3*v_b+3b^2*v) <= 4-(12/5)b^2.
    # Max of b^2*(4-(12/5)b^2) is 5/3.
    assert 3 - r(1, 10)*speed_b == r(12, 5)
    T, sqrtT = 5, r(9, 4)
    assert 4*q < T and T < sqrtT**2 and r(5, 3) < r(13, 10)**2
    k = r(20)
    L = k**2
    # For k>=20, D>=L>=400, L/D<=1, theta/D<=theta/400.
    # W00: discard the two nonnegative terms in the bracket.
    assert 1 + p/4*(4*theta*h/L + 2*speed*p*theta**2/L**2
                     + 2*theta*p*(2*speed+C)/L) < 2
    # W11: L>=theta, so the term proportional to L^2-theta^2 is nonnegative.
    assert 1 + 2*speed*10*T/L < 2
    # W22: |1-2L/D|<=1.
    assert speed*p**2/4 + C < 6
    # W01 excluding -k sqrt(T) z b l. Use |p l|<=10 and
    # theta P + 2 theta + 6L <= 6D.
    assert sqrtT/k*(speed*p*T/L + h + speed*p*10/2 + 3*speed*p) < 2
    # W02.
    assert G + speed*p*T/L + speed*p*theta*(1+p*p/4)/L < 9
    # W12 excluding -k sqrt(T) z b (L/D)^2.
    assert sqrtT/k*((2*speed*T + 2*speed*theta + theta**2)/L
                    + speed*p*p/2 + speed*10) < 2
    # Robin term. Use sqrt(.03)<.174.
    norm = r(29, 100)
    assert a < r(174, 1000)**2
    assert r(174, 1000) + 2/k + C/L < norm
    assert speed_b*norm + speed*norm**2 < 2
    # Lower bounds on row dominance margins including the Robin correction.
    # All three quadratic lower bounds increase for k>=20.
    for slope, offset in [(17, 2+2+9+2), (r(183, 10), 2+2+2+2),
                          (r(13, 10), 6+9+2+2)]:
        assert 2*zmin*k > slope
        margin = zmin*L - slope*k - offset
        assert margin > 0
        print("row margin at k=20 at least", margin)


def reduced_matrix(x, k, data):
    """Regular form of JRR equations. Names follow the module docstring."""
    C, p, q, Z, Zp, Zpp, Hp, Hpp, v, vb, *_ = data
    b, z, T, L, l = x, 1/q, 4/Z, k*k, Zp/Z
    theta = C*b*q
    D = L + theta
    P = 2 - b**2*p**2/2
    h = Hp*z/b
    G = (h + 2*v*p)/b
    WK = -l*G/2 - v*p*p*Zpp/(2*Z) + 3*v*p*p*l*l/4
    W0 = 2*v/b**2 - vb/b + z*Hpp/b**2
    M = np.zeros((len(b), 3, 3))
    M[:, 0, 0] = W0 + z*L + p/(4*D**2)*(
        2*L*v*p*b*b*T - 4*theta*D*h - v*p*theta**2*P
        + 4*v*p*L**2 - 2*theta*D*p*(2*v + b**3*C))
    M[:, 0, 1] = M[:, 1, 0] = -k*np.sqrt(T)/(4*D**2)*(
        -4*v*p*b*b*T - 4*D*h + 4*z*D*D*b*l + 2*D*v*b*p*p*l
        - 2*v*p*(theta*P + 2*theta + 6*L))
    M[:, 0, 2] = M[:, 2, 0] = L/(4*D**2)*(
        -4*v*p*b*T - 4*D*G + 2*v*p*C*q*(2 + b*b*p*p/2))
    M[:, 1, 1] = (z*L + WK - 2*v*b*p*l*T/D
                  + T*(z*b*b*(L**2-theta**2) + 2*v*T*b**2
                       + v*L*(2 + b*b*p*p/2))/D**2)
    M[:, 2, 2] = (z*L + 2*L*v*T/D**2 + v*p*p*L*L/(2*D**2)
                  + 2*v*q*q*C*C/D**2 - v*p*p/4 + b*C*(1-2*L/D))
    M[:, 1, 2] = M[:, 2, 1] = -k*np.sqrt(T)/D**2*(
        2*v*b*T - theta*(2*v/b + z*b*theta) + v*b*L*p*p/2
        - D*v*p*l + z*b*L**2)
    return M


if __name__ == "__main__":
    envelopes()
    for eps in [0, r(1, 10)]:
        certify_profiles(eps)
        x = np.linspace(.002, 1, 501)
        data = profile(eps)(x)
        for k in [.2, 2, 20, 30]:
            delta = np.max(np.abs(matrix(x, k, data) - reduced_matrix(x, k, data)))
            assert delta < 1e-7
            print(eps, "pointwise comparison k", k, "max error", delta)

