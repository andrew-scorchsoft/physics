"""Steps 1 and 4 of the proof, the closed-form masses and the two slips, redone from scratch. Needs sympy.
Usage: python3 referee-1-proof.py PATH_TO/referee-1-flag8.py     (only its two stored lists of coefficients are read, as data)"""
import ast, re, sys, math
import sympy as sp
R = sp.Rational; A1, A2, A3, X, Y, Z, u, y, x, s = sp.symbols("A1 A2 A3 X Y Z u y x s")
A = (A1, A2, A3)
# Step 1. Ricci of diag(A) on SU(3)/T, roots of equal Killing norm: R_kk (orthonormal), up to one overall scale k
def ric(a, b, c): return R(1, 2)*(a**2 - b**2 - c**2 + 6*b*c)/(a*b*c)        # same shape as 2610.08939 (3.16), half its overall scale
rc = [ric(A1, A2, A3), ric(A2, A3, A1), ric(A3, A1, A2)]
sq = [X, Y, X + 2*Z + Y]                                                     # f1^2, f2^2, f3^2 with Z = f1 f2
w = [sq[k]/A[k]**2 for k in range(3)]
eqs = [rc[k] - (sum(w)/3 - w[k]/2) for k in range(3)]                        # S_kk = |w|^2/3 - w_k/2 for G = *w
M, rhs = sp.linear_eq_to_matrix(eqs, [X, Y, Z]); print("determinant of the flux system:", sp.factor(M.det()))
sol = {k: sp.factor(v) for k, v in sp.solve(eqs, [X, Y, Z], dict=True)[0].items()}
con = sp.numer(sp.together(sol[X]*sol[Y] - sol[Z]**2)); con = sp.factor(con)
t, e2, e3 = sp.symbols("t e2 e3")
E1, E2, E3 = A1+A2+A3, A1*A2+A1*A3+A2*A3, A1*A2*A3
form = lambda T, P: (5 - 22*P)**2*(4*(1728*T**2 + 80*T + 1)*P - (1620*T**2 + 76*T + 1))
target = sp.expand((5-22*e2)**2*(4*e2-1) + (5-22*e2)*e3*(320*e2-76) + e3**2*(4*1728*e2-1620))   # = 9 Sigma with e1 = 1
hom = sum(c*e2**i*e3**j*E1**(8 - 2*i - 3*j) for (i, j), c in sp.Poly(target, e2, e3).terms())     # homogeneous of weight 8
hom = sp.expand(hom.subs({e2: E2, e3: E3})); q, r = sp.div(sp.Poly(sp.expand(con), *A), sp.Poly(hom, *A))
print("my condition f1^2 f2^2 = (f1 f2)^2 is a multiple of the paper's 9 Sigma: remainder", r.as_expr(), "| factor", sp.factor(q.as_expr()))
print("bracket identity:", sp.expand(target.subs(e3, t*(5-22*e2)) - form(t, e2)) == 0, "| disc of 1728t^2+80t+1:", 80**2-4*1728)
T = -(u-26)/(27*(u-48)); P2 = (u**2-8*u+720)/(4*(u**2+512)); P3 = (u-26)*(u**2-88*u+2800)/(54*(u-48)*(u**2+512))
print("curve solves it:", sp.simplify(form(T, P2)) == 0, sp.simplify(T*(5-22*P2) - P3) == 0)
D = 4*(u-26)**2*(u-8)*(u**2-72*u+800)*(3*u**2+20*u+1808)/(27*(u-48)**2*(u**2+512)**3)
print("discriminant:", sp.simplify(sp.discriminant(x**3-x**2+P2*x-P3, x) - D) == 0)
tot = sp.factor(sp.together(sum(w).subs(sol)))
print("weighted sum of f^2:", tot, "| 8e2-1 =", sp.factor(8*P2-1), "| e2 > 0: disc", 64-2880)
# Step 4
src = open(sys.argv[1]).read(); NUM = ast.literal_eval(re.search(r"^NUM=(\{.*?\})\s*$", src, re.S | re.M).group(1))
den = (u-48)**7*(u**2-16*u+928)**12
rhos = {}
for key, sval in (("4", R(1)), ("4.45", R(89, 80))):
    co, dd = NUM[key]
    N = sp.Poly([R(c, dd) for c in co], u)
    a = sp.Poly(N.as_expr().subs(u, 58+y).expand(), y).all_coeffs()
    b = sp.Poly(sum(c*(8+14*y)**(31-i)*(1+y)**i for i, c in enumerate(N.all_coeffs())).expand(), y).all_coeffs()
    print("s =", sval, "degree", N.degree(), "| u=58+y: coefficients", len(a), "all negative:", all(c < 0 for c in a), "| u=(8+14y)/(1+y):", len(b), "all positive:", all(c > 0 for c in b),
          "| divisible by u^2+512:", sp.rem(N, sp.Poly(u**2+512, u)).is_zero, "| limit", N.LC())
    rhos[key] = lambda v, N=N: float(N.as_expr().subs(u, sp.nsimplify(v))/den.subs(u, sp.nsimplify(v)))
# Exact masses
p22 = x*(x-16)*(x-20)*(x-32)*(x-40)*(x-56)*(x**2-60*x-288)*(x**2-48*x+48)*(x**2-28*x+64)
p44 = (x-72)*(x-40)**2*(x-24)**3*(x-16)**2*(x**2-80*x-512)*(x**2-56*x+256)
print("rho_1 from the roots:", p22.subs(x, -4)/4**12, p44.subs(x, -4)/4**12, "| from the numerator:", rhos["4"](8))
print("rho_s, s=89/80, from the roots:", float(p22.subs(x, -R(89, 20))/4**12), float(p44.subs(x, -R(89, 20))/4**12), "| from the numerator:", rhos["4.45"](8))
for v in ("9.37", "12.2", "71.3", "1234.5"): print("   rho_1(%s) = %.8g   rho_s = %.8g" % (v, rhos["4"](v), rhos["4.45"](v)))
# Slip in 2610.08939 (3.32): derive P(s2) from Sigma = 0 and s1 = s2/sqrt(1-6 s2+s2^2)
s1, s2 = sp.symbols("s1 s2"); S = sp.numer(sp.together(hom.subs({A1: 1/s1, A2: 1/s2, A3: 1})))
even = sum(c*s1**k for (k,), c in sp.Poly(S, s1).terms() if k % 2 == 0); odd = sp.expand(S - even)
q2 = s2**2/(1 - 6*s2 + s2**2)
res = sp.factor(sp.numer(sp.together(sp.expand(even**2 - odd**2).subs(s1, sp.sqrt(q2)))))
print("elimination:", [(sp.Poly(f, s2).degree(), sp.Poly(f, s2).all_coeffs()) for f, m in sp.factor_list(res)[1]])
