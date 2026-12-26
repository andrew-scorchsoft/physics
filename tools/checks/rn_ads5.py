"""Claim C07: squared butterfly velocity of the charged AdS5 brane in arXiv:2305.00298, Eqs. (60)-(62).

h(r) = r^2 (1 - rh^4/r^4) + M (rh^2/r^4 - 1/r^2),  T = h'(rh)/(4 pi),  v_B^2 = 2 pi T/(3 rh).
Uses exact fractions with rh = 1, so 0 < M < 2.
"""
from fractions import Fraction as F

def slope(M):               # h'(1), term by term: r^2 - r^-2 + M (r^-4 - r^-2)
    return 2 + 2 + M * (-4 + 2)

for M in (F(0), F(1, 2), F(1), F(3, 2), F(2)):
    v2 = slope(M) / 6       # 2 pi T / 3 = h'/6
    assert v2 == F(2, 3) * (1 - M / 2)
    print(f"M = {float(M):.1f}   v_B^2 = {float(v2):.3f}   printed formula = {float(F(2,3)*(1-M/4)):.3f}   c_s^2 = 0.333")
print("The squared butterfly velocity drops below 1/3 once M > 1 and reaches zero at M = 2.")
