"""F-REFEREE checks of the 'mismatched speed' claim.  OMP_NUM_THREADS=1, a few seconds.
(1) 2D, general metric: matter bracket {h[N],h[M]} = kappa int S^i(N d_iM - M d_iN), up to a total divergence.
(2) d_i(f N^2 S^i) - f d_i(N^2 S^i) = N^2 p |grad f|^2: the identity behind the short proof.
(3) Same condition from the covariant action: vary the time function T in L=-(1/2)g^{ab}f_a f_b+(1-kappa)/2 (n.df)^2.
(4) A circle-valued scalar (winding) escapes: f=x, p=const, N=1.
(5) Two single-valued scalars of equal speed escape at one instant: S=(cos y, 0), N=1.
"""
import sympy as sy
from sympy.calculus.euler import euler_equations
x, y, k = sy.symbols("x y kappa"); X = (x, y)
f, p, N, M, a, b, c = [sy.Function(s)(x, y) for s in "f p N M a b c".split()]
V = sy.Function("V"); G = sy.Matrix([[a, b], [b, c]]); r = sy.sqrt(a*c - b*b); Gi = G.inv()
gf = sy.Matrix([f.diff(q) for q in X]); up = Gi*gf
div = lambda v: sum(v[i].diff(X[i]) for i in range(2))
Hf = lambda L: L*r*sy.diff(V(f), f) - div(k*L*r*up)      # delta h[L]/delta f
Hp = lambda L: L*p/r                                     # delta h[L]/delta p
S = p*up
lhs = Hf(N)*Hp(M) - Hp(N)*Hf(M)
rhs = k*sum(S[i]*(N*M.diff(X[i]) - M*N.diff(X[i])) for i in range(2))
print("(1) bracket minus target minus divergence:",
      sy.simplify(sy.expand(lhs - rhs - div([k*(-N*M*p*up[i] + M*N*p*up[i]) for i in range(2)]))))
print("(2) identity:", sy.simplify(div([f*N**2*S[i] for i in range(2)]) - f*div([N**2*S[i] for i in range(2)])
      - N**2*p*(gf.T*up)[0]))

# (3) 1+1D, lapse n, shift s, spatial metric q; T = t + eps*chi, first order in eps
t, e = sy.symbols("t epsilon")
F, n, s, q, ch = [sy.Function(z)(t, x) for z in ("F", "n", "s", "q", "chi")]
gi = sy.Matrix([[-1/n**2, s/n**2], [s/n**2, 1/q - s**2/n**2]])
d = lambda u: sy.Matrix([u.diff(t), u.diff(x)])
T = t + e*ch; dT, dF = d(T), d(F)
L = n*sy.sqrt(q)*(1 - k)/2*((dT.T*gi*dF)[0]**2/(-(dT.T*gi*dT)[0]))
L1 = sy.diff(L, e).subs(e, 0).doit()
eq = euler_equations(L1, [ch], [t, x])[0].lhs
P = sy.sqrt(q)*(F.diff(t) - s*F.diff(x))/n               # momentum density of F
print("(3) T-equation - (1-kappa) d_x(N^2 S^x):",
      sy.simplify(eq - (1 - k)*sy.diff(n**2*P*F.diff(x)/q, x)))

# (4)
print("(4) f=x, p=1, N=1 on a flat torus: div(N^2 S) =",
      sy.simplify(div([(N**2*S[i]).subs({N: 1, p: 1, a: 1, b: 0, c: 1, f: x}).doit() for i in range(2)])))
f1, f2, p1, p2 = sy.sin(x), sy.cos(x), sy.cos(y)*sy.cos(x), -sy.cos(y)*sy.sin(x)   # two real scalars, no winding
S2 = [sy.simplify(p1*sy.diff(f1, z) + p2*sy.diff(f2, z)) for z in X]
print("(5) two scalars of equal speed: S =", S2, " div S =", sum(sy.diff(S2[i], X[i]) for i in range(2)))
