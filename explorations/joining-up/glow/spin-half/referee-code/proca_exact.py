"""Exact (symbolic) check of the massive spin-1 line matrix C = a + b (direction of p)^2. m = 1, inner line at rest, kick along z.
x = Q^2 = r + 1/r - 2 makes every momentum rational in r, so a and b are proved, not fitted."""
import sympy as sp
r, f2, f0 = sp.symbols('r f2 f0'); x = r+1/r-2; pz = (r-1/r)/2
et = sp.diag(1, -1, -1, -1); l = sp.Matrix([1, 0, 0, 0]); p = sp.Matrix([x/2, 0, 0, pz]); q = l+p
assert sp.simplify((q.T*et*q)[0]-1) == 0 and sp.simplify((p.T*et*p)[0]+x) == 0
low = lambda v: et*v
def T(k1, e1, k2, e2):   # stress tensor between line k1 (out) and k2 (in), upper indices
    F1 = k1*e1.T-e1*k1.T; F2 = k2*e2.T-e2*k2.T
    FF = (F1*et*F2.T*et).trace(); AA = (e1.T*et*e2)[0]
    S = -(F1*et*F2.T); S = S+S.T; A = e1*e2.T+e2*e1.T
    return (S+A+et*(FF/2-AA)).applyfunc(sp.together)
el = [sp.Matrix([0]+[int(i == j) for j in range(3)]) for i in range(3)]
eq = [el[0], el[1], sp.Matrix([pz, 0, 0, 1+x/2])]
Ts = [[T(q, a, l, b) for b in el] for a in eq]
for row in Ts:
    for t in row: assert all(sp.simplify(z) == 0 for z in (t*low(p)))     # conserved
C = sp.zeros(3)
for i in range(3):
    for j in range(3):
        for a in range(3):
            A, B = Ts[a][i], Ts[a][j]
            C[i, j] += f2*((A*et*B.T*et).trace()-(A*et).trace()*(B*et).trace()/3)-f0/6*(A*et).trace()*(B*et).trace()
C = C.applyfunc(sp.simplify)
a = (x**2-2*x+sp.Rational(8, 3))*f2-sp.Rational(2, 3)*f0; b = -(x+x**2/4)*(sp.Rational(10, 3)*f2+sp.Rational(2, 3)*f0)
D = (C-sp.diag(a, a, a+b)).applyfunc(sp.simplify); print("C minus the formula (exact):", D)
M = sp.Matrix([[sp.diff(a, f2), sp.diff(a, f0)], [sp.diff(b, f2), sp.diff(b, f0)]])
print("determinant plus (2/3)(x + x^2/4)(x^2 - 2x + 6):", sp.simplify(M.det()+sp.Rational(2, 3)*(x+x**2/4)*(x**2-2*x+6)))
