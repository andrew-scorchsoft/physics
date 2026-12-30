"""Check the k-dependence in 'D-instanton Effects on a D3-brane' (arXiv:2602.21281, Scheinpflug, Wang, Yin).
They find the k-instanton D^4F^4 coefficient p(k)/k. Green and Gutperle (hep-th/0002011) predict sum_{d|k} 1/d.
Everything here is exact rational arithmetic except the last block (a one-dimensional integral)."""
from fractions import Fraction as F
from itertools import permutations
import math, random

def partitions(n, m=None):
    m = n if m is None else m
    if n == 0: yield (); return
    for i in range(min(n, m), 0, -1):
        for p in partitions(n - i, i): yield (i,) + p

def weight(lam, e1, e2, m):
    """Residue of their integrand (C.24) at the Young diagram lam, centre of mass included."""
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    w = F(1); e = e1 + e2
    for i, r in enumerate(lam):
        for j in range(r):
            a, l = r - j - 1, conj[j] - i - 1
            E = -l * e1 + (a + 1) * e2            # tangent weights are E and e-E
            w *= (E - m) * (e - E - m) / (E * (e - E))
    return w

def Zfull(k, e1, e2, m): return sum(weight(l, e1, e2, m) for l in partitions(k))

def log_series(Z):
    """Connected part: coefficients of ln(1+Z1 q+Z2 q^2+...)"""
    L = {}
    for k in sorted(Z): L[k] = Z[k] - sum(F(j, k) * L[j] * Z[k - j] for j in range(1, k))
    return L

random.seed(1); K = 8
print("1. The deformed integral. c = (e1-m)(e2-m)/(e1 e2) is the centre-of-mass factor.")
for trial in range(3):
    e1, e2, m = [F(random.randint(1, 40), random.randint(1, 9)) for _ in range(3)]
    e1 += F(1, 101); e2 += F(1, 103)
    Z = {k: Zfull(k, e1, e2, m) for k in range(1, K + 1)}
    c = (e1 - m) * (e2 - m) / (e1 * e2); L = log_series(Z)
    ok = all(L[k] == c * sum(F(1, d) for d in range(1, k + 1) if k % d == 0) for k in L)
    print("   trial", trial, "Z1 = c:", Z[1] == c, "| ln Z = c * sum_{d|k} 1/d for k<=8, exactly:", ok)

print("2. Their reduced integral Z_k/c at fixed small e1,e2 along different routes to zero deformation")
for name, f in (("m -> 0 (their choice, c=1)", lambda a, b: a * F(1, 10**9)), ("m -> e1 (c=0)", lambda a, b: a * (1 - F(1, 10**9))),
                ("m = 3 e1", lambda a, b: 3 * a)):
    e1, e2 = F(1, 1000), F(7, 3000); m = f(e1, e2); c = (e1 - m) * (e2 - m) / (e1 * e2)
    print(f"   {name:28s} c={float(c):8.4f}  ", [round(float(Zfull(k, e1, e2, m) / c), 5) for k in range(1, 6)])
print("   p(k)            ", [sum(1 for _ in partitions(k)) for k in range(1, 6)])
print("   sum_{d|k} 1/d   ", [round(sum(1 / d for d in range(1, k + 1) if k % d == 0), 5) for k in range(1, 6)])

print("3. k=2, no deformation: Gauss-Bonnet integral over the relative moduli space (Eguchi-Hanson)")
# EH: ds2=dr2/f+r2(s1^2+s2^2+f s3^2)/4, f=1-a^4/r^4, r>=a, angles cover S3/Z2 (volume pi^2 with s_i/2 normalisation).
# Curvature eigenvalues of the (anti)self-dual Weyl operator: (2,2,-4)*a^4/r^6 -> |Riem|^2 = 4*(4+4+16)*a^8/r^12*... fixed below
import sympy as sp
r, a = sp.symbols('r a', positive=True)
# Compute |Riem|^2 with the Cartan frame, structure d s_i = -eps s_j s_k ; e0=dr/sqrt f, e1,2 = r s/2, e3 = r sqrt f s3/2
f = 1 - a**4 / r**4
A = [r / 2, r / 2, r * sp.sqrt(f) / 2]; N = 1 / sp.sqrt(f)
D = lambda g: sp.simplify(sp.diff(g, r) / N)
# Bianchi IX sectional and mixed curvatures (standard formulas), with d s_1 = - s_2^s_3 etc.
def curv(A):
    R = {}
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3; x, y, z = A[i], A[j], A[k]
        R[('0', i)] = sp.simplify(-D(D(x)) / x)
        # R_{jkjk}
        R[('s', i)] = sp.simplify(-D(y) * D(z) / (y * z) + (2 * x**2 * (y**2 + z**2) - 3 * x**4 + (y**2 - z**2)**2) / (4 * x**2 * y**2 * z**2))
        # R_{0ijk} from d(x' s_i) terms
        R[('m', i)] = sp.simplify((-D(x) * 2 * x + D(y) * (x**2 + y**2 - z**2) / y + D(z) * (x**2 + z**2 - y**2) / z) / (2 * x * y * z))
    return R
R = curv(A)
ric = sp.simplify(R[('0', 0)] + R[('0', 1)] + R[('0', 2)]); print("   Ricci R_00 =", ric, "(0 means Ricci-flat, so the frame formulas are right)")
print("   R_1212-type:", R[('0', 2)], R[('s', 2)], " mixed:", R[('m', 2)])
# Euler density: (1/8pi^2) * (sum over i of 2*(R0i0i R jkjk) + 2*(R0ijk)^2 ) summed appropriately -> |Riem|^2/(32 pi^2) for Ricci-flat
riem2 = sp.simplify(4 * sum(R[('0', i)]**2 + R[('s', i)]**2 + 2 * R[('m', i)]**2 for i in range(3)))
vol = 8 * sp.pi**2                                  # volume of s1^s2^s3 over S3/Z2 when ds1=-s2^s3 (SU(2) has 16 pi^2)
bulk = sp.simplify(sp.integrate(sp.simplify(riem2 * N * A[0] * A[1] * A[2]), (r, a, sp.oo)) * vol / (32 * sp.pi**2))
print("   |Riem|^2 =", sp.factor(riem2), "  bulk Euler integral =", bulk, "(the full Euler number is p(2)=2)")

print("4. Powers of k in the measure: orthonormal U(1) generator is 1/sqrt(k), so x~ = sqrt(k) x_CM")
for nb, nf in ((4, 8), (10, 16)):
    print(f"   {nb} bosonic + {nf} fermionic centre-of-mass modes, times 1/Vol U(1): k^({F(nb,2)-F(nf,2)-F(1,2)})")
print("   2602.21281 (4.14) has k^(-7/2) but only pulls out the 4+8 modes; that gives k^(-5/2).")
print("   Total: -5/2 + 2 (four photon insertions, 4.20) + 1/2 (4.23) =", F(-5, 2) + 2 + F(1, 2))
