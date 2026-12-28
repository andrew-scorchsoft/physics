"""Added after the freeze. First-order coupling between traceless matter and a time shift tau=Y_l of the edge, in A - (3/R^2) V4.
h = 2 om eta with om = t r^l Y_l (wave equation holds, so T_ab ~ d_a d_b om is traceless and conserved). R=1."""
from fractions import Fraction as Q
# area: 2 d_t om ; V4: 4 int r^2 [om(1-r,r)-om(r-1,r)] dr = 8 int r^(l+2)(1-r) dr ; edge Hessian in tau is zero
c=lambda l:2-3*8*Q(1,(l+3)*(l+4))
print({l:str(c(l)) for l in range(6)})
# control, l=1: tau=z is a boost, which turns t z into t^2+z^2; A - 3 V4 of that must match (all over 4 pi/3)
A=Q(2); V=4*(3*Q(2,3)*Q(1,60)+2*Q(1,30))
print('boost control',A-3*V,'=',c(1))
