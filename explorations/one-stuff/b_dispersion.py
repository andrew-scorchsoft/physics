"""Closure needs energy flux = c^2 x momentum density (D263, route B).

One space dimension, field f, momentum p, energy density
    e = p^2/2 + c^2 f'^2/2 + a^2 f''^2/2     (w^2 = c^2 k^2 + a^2 k^4)
Claim: {e[N], e[M]} = int (N M' - M N') S,  S = c^2 p f' + a^2 (f'' p' - f''' p).
Checked with the Euler operator, which kills exactly the total derivatives.
Then S/P for a plane wave is (group velocity)(phase velocity).
"""
import sympy as sp
x, c, a, cg = sp.symbols('x c a c_g', positive=True)
f, p, N, M = [sp.Function(n)(x) for n in 'fpNM']
D = lambda q, n=1: sp.diff(q, x, n)
dHf = lambda N: -c**2*D(N*D(f)) + a**2*D(N*D(f, 2), 2)
bracket = dHf(N)*M*p - dHf(M)*N*p
S = c**2*p*D(f) + a**2*(D(f, 2)*D(p)-D(f, 3)*p)
diff = sp.expand(bracket - (N*D(M)-M*D(N))*S)
def euler(expr, u):
    out = 0
    for n in range(0, 9):
        s = sp.Symbol('s')
        d = expr.diff(D(u, n) if n else u)
        out += (-1)**n*(sp.diff(d, x, n) if n else d)
    return sp.simplify(sp.expand(out))
print("bracket minus claim is a total derivative:", all(euler(diff, u) == 0 for u in (f, p, N, M)))
wrong = sp.expand(bracket-(N*D(M)-M*D(N))*c**2*p*D(f))
print("control, with S replaced by c^2 P:        ", all(euler(wrong, u) == 0 for u in (f, p, N, M)))
k, t = sp.symbols('k t', positive=True)
w = sp.sqrt(c**2*k**2+a**2*k**4)
wave = sp.cos(k*x-w*t); sub = lambda e: e.subs(p, sp.diff(wave, t)).subs(f, wave).doit()
av = lambda e: sp.integrate(sp.expand(sub(e).subs(t, 0)), (x, 0, 2*sp.pi/k))
r = sp.simplify(av(S)/av(p*D(f)))
print("S/P on a wave:", sp.factor(r), "  equals v_g v_p:", sp.simplify(r-sp.diff(w, k)*w/k) == 0)
W = sp.Function('W'); K = sp.Symbol('K', positive=True)
print("v_g v_p = c_g^2 for all k forces w^2 =", sp.dsolve(sp.Eq(W(K).diff(K), cg**2), W(K)).rhs, " with K = k^2")
