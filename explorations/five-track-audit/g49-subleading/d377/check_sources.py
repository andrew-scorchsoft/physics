"""Exact exponent bookkeeping in Sen-Zwiebach (5.20,5.24,5.27)."""
from fractions import Fraction as F
# Number of disks, strips for labelled cubic 2-loop four-point theta core.
V, E, no = 6, 7, 4
assert 3*V==2*E+no
assert E-V+1==2
for g,b in [(0,3),(1,1)]:
    x=3*g-3+F(3*b,2)+F(3*no,4)
    assert x==F(9,2)
    K_N_prime=b-F(no,2)
    K_Omega_prime=V-E-b
    assert K_N_prime+K_Omega_prime==-3
    assert 2*g+b-2+F(no,2)==3
    # g_o²=gs K^-1 eta_c^(3/2): six-point cubic coupling power.
    assert (3, -3, F(9,2))==(3, V-E-F(no,2), x)
print("common all-open cell coupling and K exponents verified")
