"""Referee check, written before reading PROOF.md.

Supersymmetry (if the D^4R^4 completion is unique) gives one universal relation
Delta f = lambda f for the D^{2k}R^4 coupling of a D-dimensional maximal theory.
We do NOT take lambda from the literature.  We calibrate it on perturbative
string theory, which exists: each known genus-g term must be an eigenfunction.
Then we ask whether a constant 11D coupling, reduced on a torus, passes.

Scalars: log radii b_1..b_n (n = 11-D) of the 11D torus.  Exact rationals.
Moduli metric G = 1 + J/(D-2), inverse 1 - J/9.  Axions: metric, 3-form, dual
6-form and (n=8) dual graviton.  f = exp(w.b) gives (w.w - 2rho.w)/2.
D = 9 (n = 2) is left out: one scalar there is an R-symmetry singlet, so an extra
first-derivative term is allowed and the bare Laplacian is not the right operator.
"""
from fractions import Fraction as F
from itertools import combinations as C

def roots(n):
    R = []
    def add(idx, sgn=1):
        v = [0]*n
        for i in idx: v[i] += sgn
        return v
    for i, j in C(range(n), 2):
        v = [0]*n; v[i], v[j] = -1, 1       # larger index is the 'M-circle' last
        R.append(v)
    R += [add(c) for c in C(range(n), 3)]
    R += [add(c) for c in C(range(n), 6)]
    if n == 8:
        R += [[1 + (i == j) for i in range(8)] for j in range(8)]
    return R

def dot(u, v):
    return sum(F(a)*b for a, b in zip(u, v)) - F(sum(u))*sum(v)/9

def eig(w, n):
    two_rho = [sum(c) for c in zip(*roots(n))]
    return (dot(w, w) - dot(two_rho, w))/2

def eleven(n, k):
    """constant 11D D^{2k}R^4 coupling, in D-dim Einstein frame"""
    D = 11 - n
    return [F(6 + 2*k, D - 2)]*n

def string(n, k, g):
    """10D string-frame genus-g term e^{(2g-2)phi} D^{2k}R^4 on the last n-1
    circles; circle 0 is the M-theory circle, phi = 3/2 b_0,
    string radii: log r_i = b_i + b_0/2."""
    D = 11 - n
    phi = [F(3, 2)] + [F(0)]*(n-1)
    logV = [F(n-1, 2)] + [F(1)]*(n-1)
    # e^{(D-2)a} e^{-2phi} V = 1
    a = [(2*p - v)/F(D-2) for p, v in zip(phi, logV)]
    return [(D - 8 - 2*k)*x + (2*g-2)*p + v for x, p, v in zip(a, phi, logV)]

known = {0: [0, 1], 2: [0, 2]}   # R^4: genus 0,1 ; D^4R^4: genus 0,2
print("k  D  eigenvalue from string genera     11D constant   mismatch")
for k in (0, 2):
    for n in range(3, 9):
        s = [eig(string(n, k, g), n) for g in known[k]]
        e = eig(eleven(n, k), n)
        D = 11-n
        lit = F(3*(11-D)*(D-8), D-2) if k == 0 else F(5*(12-D)*(D-7), D-2)
        print(k, D, [str(x) for x in s], str(e), str(s[0]-e), "literature", lit)
        assert s[0] == lit
        assert s[0]-e == (0 if k == 0 else F(20, 9))
print("D^6R^4 at 11D: 10 f = f0^2 ; f0 = 4 zeta(2) -> f = 8 zeta(2)^2/5 (the known genus-2 IIA value)")
for n in range(3, 9):
    D = 11-n
    assert F(6*(14-D)*(D-6), D-2) - eig(eleven(n, 3), n) == 10
print("all assertions pass")
