"""Referee 3, step (i) of the proof of Theorem 2: transverse-traceless fields from two scalar functions.
Needs sympy, about 15 seconds. Checks the formula on random polynomial data for l = 2 to 5, with exact fractions, and
then checks that a field found without the formula is rebuilt exactly."""
import random, itertools, sympy as sp
x = sp.symbols("x1:4"); R3 = range(3); eps = sp.LeviCivita
r2 = sum(c**2 for c in x); random.seed(3)
ell = lambda i, f: sum(eps(i, k, m)*x[k]*sp.diff(f, x[m]) for k in R3 for m in R3 if eps(i, k, m))
lap = lambda f: sum(sp.diff(f, c, 2) for c in x)
E = sp.expand

def T(psi):
    chi = 2*psi + sum(c*sp.diff(psi, c) for c in x); L = lap(psi)
    lL = [ell(i, L) for i in R3]
    M = [[ell(i, sp.diff(chi, x[j])) for j in R3] for i in R3]
    return [[E(M[i][j] + M[j][i] - x[i]*lL[j] - x[j]*lL[i]) for j in R3] for i in R3]
curl = lambda S: [[E(sum(eps(i, k, m)*sp.diff(S[m][j], x[k]) for k in R3 for m in R3 if eps(i, k, m))) for j in R3] for i in R3]
xx = lambda S: E(sum(x[i]*x[j]*S[i][j] for i in R3 for j in R3))
div = lambda S: [E(sum(sp.diff(S[i][j], x[i]) for i in R3)) for j in R3]
zero = lambda S: all(E(c) == 0 for row in S for c in row)

def harmonic(l):
    """a random homogeneous harmonic polynomial of degree l"""
    c = [random.randint(-3, 3) or 1 for _ in range(2*l+1)]
    out, n = 0, 0
    z = x[0] + sp.I*x[1]
    for m in range(l+1):
        q = sum((-1)**k*sp.binomial(l, k)*sp.binomial(2*l-2*k, l)*sp.FallingFactorial(l-2*k, m)*r2**k*x[2]**(l-2*k-m)
                for k in range((l-m)//2+1) if l-2*k-m >= 0)
        w = E(z**m)
        out += c[n]*sp.re(1)*E(sum(t for t in sp.Add.make_args(w) if not t.has(sp.I)))*q; n += 1
        if m: out += c[n]*E(sum(t for t in sp.Add.make_args(w) if t.has(sp.I))/sp.I)*q; n += 1
    return E(out)

for l in (2, 3, 4, 5):
    lam = l*(l+1); mu = lam-2
    Y = harmonic(l); assert lap(Y).expand() == 0
    f = lambda: 1 + random.randint(1, 5)*r2 + (random.randint(1, 5)*r2**2 if l < 4 else 0)
    a, b = E(f()*Y), E(f()*Y)
    A, B = T(a/(lam*mu)), T(b/(lam*mu))
    cA = curl(A)
    F = [[E(-B[i][j] - cA[i][j]) for j in R3] for i in R3]
    xT = [E(sum(x[j]*A[i][j] for j in R3)) for i in R3]
    want = [E(-ell(i, (-lam+2)*a/(lam*mu))) for i in R3]
    print("l =", l, "| symmetric", zero([[F[i][j]-F[j][i] for j in R3] for i in R3]), "| trace 0", E(sum(F[i][i] for i in R3)) == 0,
          "| divergence 0", all(c == 0 for c in div(F)), "| x.T", all(E(p-q) == 0 for p, q in zip(xT, want)),
          "| xxE = a", E(xx(F)-a) == 0, "| xx curl E = b", E(xx(curl(F))-b) == 0)

print("a transverse-traceless field found another way: solve div = 0 and trace = 0 for a general cubic tensor, then rebuild it")
def rnd(): return sum(random.randint(-3, 3)*x[0]**i*x[1]**j*x[2]**k for i, j, k in itertools.product(range(5), repeat=3) if 3 <= i+j+k <= 4)
def rebuild(field):
    """split a and b into l parts by using ell^2, then apply the formula"""
    parts = lambda g: split(g)
    out = [[0]*3 for _ in R3]
    a, b = xx(field), xx(curl(field))
    pa, pb = split(a), split(b)
    low = [E(pa.get(l, 0)) == 0 and E(pb.get(l, 0)) == 0 for l in (0, 1)]
    for l in range(2, 9):
        n = l*(l+1)*(l*(l+1)-2)
        for g, first in ((pb.get(l, 0), True), (pa.get(l, 0), False)):
            if g == 0: continue
            t = T(g/n); t = t if first else curl(t)
            out = [[E(out[i][j]-t[i][j]) for j in R3] for i in R3]
    return out, low
def split(g):
    """projections onto each l of a polynomial of degree at most 8, by Lagrange interpolation in ell^2"""
    g = E(g); res = {}
    if g == 0: return res
    deg = sp.Poly(g, *x).total_degree(); ls = range(deg+1)
    pw = [g]
    for _ in ls[1:]: pw.append(E(sum(ell(i, ell(i, pw[-1])) for i in R3)))
    t = sp.symbols("t")
    for l in ls:
        p = sp.Poly(sp.prod([(t + m*(m+1))/sp.Integer(m*(m+1)-l*(l+1)) for m in ls if m != l]) if deg else 1, t)
        res[l] = E(sum(c*pw[k[0]] for k, c in p.terms()))
    return res
# TT field: solve div = 0 and trace = 0 among symmetric polynomial tensors of degree 3
mons = [x[0]**i*x[1]**j*x[2]**(3-i-j) for i in range(4) for j in range(4-i)]
cs = sp.symbols("c0:%d" % (6*len(mons))); S = [[0]*3 for _ in R3]; n = 0
for i in R3:
    for j in range(i, 3):
        S[i][j] = S[j][i] = sum(cs[n+k]*m for k, m in enumerate(mons)); n += len(mons)
eq = []
for e in div(S) + [E(sum(S[i][i] for i in R3))]: eq += sp.Poly(e, *x).coeffs()
sol = sp.solve(eq, cs, dict=True)[0]
free = [c for c in cs if c not in sol]; val = {c: random.randint(-3, 3) for c in free}
S = [[E(S[i][j].subs(sol).subs(val)) for j in R3] for i in R3]
back, low = rebuild(S)
print("free parameters", len(free), "| no l = 0, 1 part", low, "| rebuilt exactly", zero([[S[i][j]-back[i][j] for j in R3] for i in R3]))
