"""Exact check of the six-point obstruction (fractions only).

11D theory on a flat n-torus of volume V, D = 11-n, action R - K (d ln V)^2 - sum of
axion terms. The Laplacian of the maximal-supergravity scalar space, acting on V^p, is
    (1/2K) ( p^2 + p * d ln(measure)/d ln V ).
Supersymmetry (D^4R^4) needs   Laplacian f = lam f.   D^6R^4: (Laplacian - lam) f6 = -f0^2.
"""
from fractions import Fraction as F
from math import comb

def lam(k, D):          # Green-Russo-Vanhove eigenvalues, 1001.2535 eqs (6.2)-(6.4)
    return {0: F(3*(11-D)*(D-8), D-2), 2: F(5*(12-D)*(D-7), D-2), 3: F(6*(14-D)*(D-6), D-2)}[k]

def power(k, D):        # D^{2k}R^4 in 11D -> V^p in D-dimensional Einstein frame
    return F(6+2*k, D-2)

def laplace_11d(p, D):
    n = 11-D
    K = F(1, D-2) + F(1, n)
    # C_ijk axions: kinetic factor V^(-6/n) each, so V^(-3/n) each in the measure
    s = -F(3, n)*comb(n, 3)
    if D == 5: s += -1                      # C_{mu nu rho} dual to one scalar, V^-2
    if D == 4: s += -7*F(6, 7)              # seven C_{mu nu i} duals, V^(-12/7) each
    return (p*p + p*s)/(2*K)

def laplace_string_4d(k):   # exp(-(6+2k) phi); measure exp(34 phi); metric 4 dphi^2
    e = -(6+2*k)
    return F(e*e + 34*e, 4)

def main():
    ok = True
    print("Controls in 4D from string tree level: need -42, -60")
    print("  ", laplace_string_4d(0), laplace_string_4d(2))
    ok &= laplace_string_4d(0) == -42 == lam(0, 4) and laplace_string_4d(2) == -60 == lam(2, 4)
    # D^6R^4 string: f0 = -2 z3, f6 = (2/3) z3^2 in (s^3+t^3+u^3) normalisation -> f0^2/f6 = 6
    ok &= -(laplace_string_4d(3)-lam(3, 4)) == 6
    # 9D controls: published perturbative terms, nu^a times SL(2) eigenvalue s(s-1)
    d9 = lambda a, s: s*(s-1) + F(7, 4)*a*a + a/2
    for a, s, k in [(F(-3,7),F(3,2),0),(F(4,7),F(0),0),(F(-5,7),F(5,2),2),(F(9,7),F(3,2),2),(F(-12,7),F(0),2)]:
        ok &= d9(a, s) == lam(k, 9)
    print("  9D published R^4 and D^4R^4 terms all pass:", ok)
    print("11D theory on a torus: (Laplacian - required) for R^4, D^4R^4, D^6R^4")
    for D in range(4, 9):
        m = [laplace_11d(power(k, D), D) - lam(k, D) for k in (0, 2, 3)]
        print("   D=%d:" % D, *m)
        ok &= m == [0, F(-20, 9), -10]
    # In 9D the published operator has a first-order term that is not pure geometry,
    # so use it as published: nu = V^(3/2) (1001.2535, sections 3 and 4).
    m = [d9(power(k, 9)/F(3, 2), F(0)) - lam(k, 9) for k in (0, 2, 3)]
    print("   D=9 (published operator):", *m)
    ok &= m == [0, F(-20, 9), -10]
    print("Continuing the formula to D=11, where there are no scalars:", [-lam(k, 11) for k in (0, 2, 3)])
    ok &= [-lam(k, 11) for k in (0, 2, 3)] == [0, F(-20, 9), -10]
    # f6 = f0^2/10 with f6 multiplying s^3+t^3+u^3 = 3stu, so g3 = (3/10) g0^2 (kappa^2 = 1)
    g0, g3 = F(1, 3*2**7), F(1, 15*2**15)   # M-theory, 1808.10554 eq (1.2)
    print("g3/g0^2: derived 3/10, published M-theory value", g3/g0**2, "(string tree has 1/2)")
    ok &= g3/g0**2 == F(3, 10)
    return ok

if __name__ == "__main__":
    print("PASS" if main() else "FAIL")
