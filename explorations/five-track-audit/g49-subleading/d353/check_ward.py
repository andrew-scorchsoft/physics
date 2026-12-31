"""D353. Is P1-P2+P3 forced to vanish by the whole dotted Ward identity?
Own implementation, exact modulo a prime p = 1 mod 4 (so i exists), at random chi.
Cleared identity, with w=(J+v)^2/h^2, v3=Z/h, v^2=R/h^2 (D349 notation):
  (q+delta) A_i (1-w) - 2 D_i[(P1 J^2+P2 J v3+P3 v^2)/h] + V1_i w = 0.
V1_i is an ARBITRARY first-order operator: any coefficient polynomial in J (degree<=2) with
lambda-degree 0 or 2 on d/dlambda, 1 on d/dchi and 0 or 2 on d/dJ. No covariance is imposed."""
import random, sys
p = 2147483629
while not (p % 4 == 1 and pow(2, p-1, p) == 1 and all(p % k for k in range(3, 47000, 2))): p -= 2
I = next(pow(a, (p-1)//4, p) for a in range(2, 50) if pow(a, (p-1)//2, p) == p-1)
inv = lambda a: pow(a % p, p-2, p)

# element: {(J power, bitmask of lambdas in increasing order): coefficient}
def add(*ts):
    r = {}
    for c, a in ts:
        for k, v in a.items(): r[k] = (r.get(k, 0) + c*v) % p
    return {k: v for k, v in r.items() if v}
def sgn(a, b):
    s = 0; a >>= 1
    while a: s += bin(a & b).count("1"); a >>= 1
    return -1 if s & 1 else 1
def mul(a, b):
    r = {}
    for (m, s), v in a.items():
        for (n, t), u in b.items():
            if s & t: continue
            k = (m+n, s | t); r[k] = (r.get(k, 0) + sgn(s, t)*v*u) % p
    return {k: v for k, v in r.items() if v}
def d(a, i):      # left derivative
    return {(m, s ^ (1 << i)): v*(-1)**bin(s & ((1 << i)-1)).count("1") % p for (m, s), v in a.items() if s >> i & 1}
def dJ(a): return {(m-1, s): m*v % p for (m, s), v in a.items() if m}
lam = lambda i: {(0, 1 << i): 1}
one, J = {(0, 0): 1}, {(1, 0): 1}

B = []
for ph in (1, I):
    for j in range(3):
        m = [[0]*4 for _ in range(4)]; a, b = (j+1) % 3, (j+2) % 3; c = ph if ph == 1 else p-I
        m[a][b] = ph; m[b][a] = -ph; m[3][j] = c; m[j][3] = -c; B.append(m)
L = [add(*[(I*inv(2)*m[i][j], mul(lam(i), lam(4+j))) for i in range(4) for j in range(4) if m[i][j]]) for m in B]
LL = add(*[(1, mul(l, l)) for l in L])

def rref(rows, n):
    piv = {}
    for r in rows:
        r = r[:]
        for c, q in piv.items():
            if r[c]: f = r[c]; r = [(x-f*y) % p for x, y in zip(r, q)]
        c = next((k for k in range(n) if r[k]), None)
        if c is None: continue
        f = inv(r[c]); r = [x*f % p for x in r]
        for k in piv:
            if piv[k][c]: g = piv[k][c]; piv[k] = [(x-g*y) % p for x, y in zip(piv[k], r)]
        piv[c] = r
    return piv
def forced(piv, vec):
    v = [x % p for x in vec]
    for c, q in piv.items():
        if v[c]: f = v[c]; v = [(x-f*y) % p for x, y in zip(v, q)]
    return not any(v)

def test(chi, i, drop=None, sing=False, explicit=False):
    h = sum(x*x for x in chi) % p; hi = inv(h)
    Z = add(*[(x, l) for x, l in zip(chi, L)]); R = add((3, mul(Z, Z)), (-h*inv(2), LL))
    U = [d(l, i) for l in L]; A = add(*[(x, u) for x, u in zip(chi, U)])
    # quantities and their chi_a derivatives
    def dchi(kind, a):
        if kind == "R": return add((6, mul(Z, L[a])), (-chi[a], LL))
        if kind == "Z": return L[a]
    JJ = mul(J, J); h2, h3, h4 = hi**2 % p, hi**3 % p, hi**4 % p
    w = add((h2, JJ), (2*h3, mul(J, Z)), (h4, R))
    wa = [add((-4*chi[a]*h3, JJ), (2*h3, mul(J, L[a])), (-12*chi[a]*h4, mul(J, Z)),
              (h4, dchi("R", a)), (-8*chi[a]*h4*hi, R)) for a in range(6)]     # d/dchi_a w ; d h=2chi
    wa = [add((1, x)) for x in wa]
    def D(F, Fa): return add((1, mul(J, d(F, i))), *[(inv(2), mul(U[a], Fa[a])) for a in range(6)])
    assert not D(w, wa), "leading invariance failed"
    N = [(add((hi, JJ)), [add((-2*chi[a]*h2, JJ)) for a in range(6)]),
         (add((h2, mul(J, Z))), [add((h2, mul(J, L[a])), (-4*chi[a]*h3, mul(J, Z))) for a in range(6)]),
         (add((h3, R)), [add((h3, dchi("R", a)), (-6*chi[a]*h4, R)) for a in range(6)])]
    cols = [mul(A, add((1, one), (-1, w)))] + [add((-2, D(*n))) for n in N]       # q+delta, P1, P2, P3
    if explicit:   # truncation trap: P=(2,0,-1), q=delta=0, V1_i = h U_i.d/dchi
        res = add((2, cols[1]), (-1, cols[3]), *[(h, mul(U[a], wa[a])) for a in range(6)])
        return sorted({(j, bin(m).count("1")) for j, m in res}), res == add((2*h4, mul(R, A)))
    if sing: cols.append(mul(A, mul(JJ, add((h2, one)))))      # singular source J^2 A_i/h^2
    pairs = [mul(lam(a), lam(b)) for a in range(8) for b in range(a)]
    wl = [d(w, j) for j in range(8)]; wJ = dJ(w)
    for jp in range(3):
        P = {(jp, 0): 1}
        for c in [one]+pairs:
            cols += [mul(P, mul(c, x)) for x in wl]
        for k in range(8):
            cols += [mul(P, mul(lam(k), x)) for x in wa]
            cols.append(mul(P, mul(lam(k), wJ)))
    keys = sorted({k for c in cols for k in c})
    if drop: keys = [k for k in keys if not drop(k[0], bin(k[1]).count("1"))]
    piv = rref([[c.get(k, 0) for c in cols] for k in keys], len(cols))
    z = [0]*(len(cols)-4)
    # J=-v lemma: D_i v3 at J=-v3 (axis components)
    v3 = add((hi, Z)); DV = add((1, mul(add((-1, v3)), d(v3, i))), *[(inv(2), mul(U[a], add((hi, L[a]), (-2*chi[a]*h2, Z)))) for a in range(6)])
    return forced(piv, [0, 1, -1, 1]+z), forced(piv, [1, 0, 0, 0]+z), [forced(piv, [0]+[int(j == k) for j in range(3)]+z) for k in range(3)], len(cols), DV

random.seed(353)
for trial in range(2):
    chi = [random.randrange(1, p) for _ in range(6)]; i = random.randrange(8)
    f = test(chi, i)
    print("arbitrary V1 columns", f[3], " I_J forced:", f[0], " q+delta forced:", f[1], " single P forced:", f[2])
    assert f[0] and f[1] and not any(f[2])
chi = [random.randrange(1, p) for _ in range(6)]
g = test(chi, 2, drop=lambda j, l: (j, l) == (0, 5))
print("control, lambda^5 row dropped: I_J forced:", g[0]); assert not g[0]
s = test(chi, 5, sing=True)
print("control, singular source J^2 A/h^2 allowed: I_J forced:", s[0]); assert not s[0]
e = test(chi, 0, explicit=True)
print("P=(2,0,-1) with V1=h U.d/dchi fails only in rows (J power, lambda degree):", e[0], " residual is +-2RA/h^4:", e[1])
assert e[0] == [(0, 5)] and e[1]
