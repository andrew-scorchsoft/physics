"""Exact longitudinal form identities for Gravity 16. Run with Python and SymPy.

Use the very matrices of the checked field-equation reduction. The six real
master values and first derivatives are independent. No master equation or
endpoint condition is needed here. Apply the identities to the real and
imaginary parts separately for complex data.

Notation in the paper: Z here is J in the derivative square, Q1 and
Q2 are the outer and inner densities, F1 and F2 here are F_0 and -F_1.
HF2 below is (2-r) times F2.
"""
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

root = Path(__file__).resolve().parents[3]
j = SimpleNamespace(**run_path(str(root / "explorations/stable-shear/jrr/check.py")))
b, v, p, t, k, C, S, inv = j.b, j.v, j.p, j.t, j.kk, j.C, j.S, j.inv
psi, psi_b = j.xx, j.yy


def dot(f):
    """b d/db on background jets and undifferentiated master fields."""
    assert all(not f.diff(u) for u in psi_b)
    return b*j.db(f)


def product(x, y):
    return sum(a*c for a, c in zip(x, y, strict=True))


def apply(matrix, x):
    return [product(row, x) for row in matrix]


# Start at the wave operator. The first boundary term accounts for Y.
Tpsi = apply(j.T, psi)
Ypsi = apply(j.Y, psi)
Dpsi = [u + w*inv(v) for u, w in zip(psi_b, Ypsi, strict=True)]
wave = b*(v*product(psi_b, psi_b) + product(psi, apply(j.W, psi)))
form = b*(v*product(Dpsi, Dpsi) + product(Tpsi, apply(j.mat, Tpsi)))
assert wave == form - dot(product(psi, Ypsi))

s, A, V = b**2*S/4, -dot(C), v*inv(b**3)
d, r = j.delta*inv(b), j.m*inv(j.delta)
assert C == d*(1-r)
assert dot(r) == -r*((1-r)*(1+s) - A*inv(d))
y, z, G = psi[0]*inv(p), k*psi[1]*inv(t), b*psi[2]/2
B = r*G - A*z*inv(d)/2
assert Tpsi == [y, z, 2*B*inv(b)]

X = dot(y) + B - r*s*y
Z = dot(z) + 2*B - 2*r*s*y
U = dot(G) - B + r*s*y
assert Dpsi == [p*inv(b)*(X + (b**2+r*s)*y), t*inv(b*k)*Z, 2*inv(b**2)*U]
kinetic = 4*V*s*X**2 + V*A*inv(r*d)*Z**2 + 4*V*U**2

# First derivative. Keep the full Z and U squares throughout.
P = 2*C*s + 2*A + 2*C
Q1 = (kinetic + (4*s*r*d*(1-s*(1-r)) - dot(P))*y**2
      + 2*(dot(A)+(s-1)*A)*y*z + 8*C*s*y*B + A*z**2 + 4*d*B**2)
F1 = (b*v*S + r*b*v*S**2/4)*y**2
assert form == Q1 + dot(F1)

# Second derivative. H = 2-r is the only non-monomial denominator
# after replacing C/(1-r) by d. Multiply the identity by H**2 so
# beta = r/H and d beta/dr = 2/H**2 stay in the Laurent algebra.
H = 2-r
Q2_scaled = (
    H**2*kinetic + 4*s*r*d*(H*y + (H+r)*(1-r)*G/2)**2
    + (4*d*r**2*H**2 - 4*C*r**2*H + 4*C*r*(1-r))*G**2
    + A*((H*(z-y)-r*G)**2 + (H*y-r*G)**2)
    + H**2*(4*(C*s+A)*y*X - 2*A*z*X - 2*A*y*Z) - 4*C*r*H*G*U
)
HF2 = H*(-2*C*s*y**2 + 2*A*(y*z-y**2)) + 2*C*r*G**2
assert H**2*Q1 == Q2_scaled + H*dot(HF2) - dot(H)*HF2
print("Both longitudinal form identities hold exactly, including all three squares.")
