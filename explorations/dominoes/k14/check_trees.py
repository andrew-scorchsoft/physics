"""Sanity checks on trees.py in exact rational arithmetic."""
from fractions import Fraction as F
import random
from trees import *
random.seed(1)
def pt(n):
    z = [F(random.randint(-99, 99), random.randint(1, 30)) for _ in range(n)]
    lt = [(F(random.randint(-40, 40)), F(random.randint(1, 41))) for _ in range(n-2)]
    return complete(z, lt)
lam, lt = pt(6)
for h in [(1,1,1,-1,-1,1), (1,1,-1,-1,-1,1)]:
    a = gluon(lam, lt, h)(range(6)); b = gluon(lam, lt, h, ((-4, 9), (1, 6)))(range(6))
    print("gluon 6pt", h, "independent of reference spinors:", a == b, "nonzero:", a != 0)
pt6 = [ang(lam[i], lam[(i+1) % 6]) for i in range(6)]
d = 1
for x in pt6: d *= x
print("Parke-Taylor ratio (constant):", gluon(lam, lt, (1,1,1,-1,-1,1))(range(6))/(ang(lam[3], lam[4])**4/d))
print("gluon all-plus, one-minus vanish:", gluon(lam, lt, (1,)*6)(range(6)) == 0, gluon(lam, lt, (-1,1,1,1,1,1))(range(6)) == 0)
for h in [(1,1,1,-1,-1,1), (1,1,-1,-1,-1,1)]:
    m = [graviton(lam, lt, h, fixed=f) for f in [None, (0, 1, 2), (4, 0, 3)]]
    print("graviton 6pt", h, "same for three choices of KLT legs:", m[0] == m[1] == m[2], "nonzero:", m[0] != 0)
lam, lt = pt(4)
m = graviton(lam, lt, (-1, -1, 1, 1))
a12 = ang(lam[0], lam[1]); N = 1
for i in range(4):
    for j in range(i+1, 4): N *= ang(lam[i], lam[j])
ref = a12**8*sq(lt[0], lt[1])/(N*ang(lam[2], lam[3]))
print("graviton 4pt over <12>^8[12]/(<34> prod<ij>):", m/ref)
