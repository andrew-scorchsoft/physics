"""D353. Is P1-P2+P3 forced to vanish by the whole dotted Ward identity?
Exact modulo a prime p = 1 mod 4 (so i exists), at random chi. J is a full triplet unless stated.
Cleared identity, w=(J+v)^2/h^2, v^c=Z^c/h, on multiplying D_i C1 + V1_i C0 + delta A_i = 0 by (1-w)
and using D_i w = 0:   (q+delta) A_i (1-w) - 2 D_i[(P1 J^2+P2 J.v+P3 v^2)/h] + V1_i w = 0.
V1_i is any first-order operator whose coefficients have the J and lambda degrees allowed by weight
(chi 1, J 2, lambda 3/2, V1 5/2), with ARBITRARY dependence on chi and no covariance imposed.
The first version of this script used J on one axis and left out lambda^3 d/dJ. A hostile reader
showed that on one axis that term removes the constraint. Both facts are tested below."""
import random, sys
p = 2147483629
while not (p % 4 == 1 and pow(2, p-1, p) == 1 and all(p % k for k in range(3, 47000, 2))): p -= 2
I = next(pow(a, (p-1)//4, p) for a in range(2, 50) if pow(a, (p-1)//2, p) == p-1)
inv = lambda a: pow(a % p, p-2, p)

# element: {(J exponents j1,j2,j3, bitmask of lambdas in increasing order): coefficient}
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
            k = ((m[0]+n[0], m[1]+n[1], m[2]+n[2]), s | t); r[k] = (r.get(k, 0) + sgn(s, t)*v*u) % p
    return {k: v for k, v in r.items() if v}
def d(a, i):      # left derivative
    return {(m, s ^ (1 << i)): v*(-1)**bin(s & ((1 << i)-1)).count("1") % p for (m, s), v in a.items() if s >> i & 1}
def dJ(a, c):
    return {(tuple(x-(k == c) for k, x in enumerate(m)), s): m[c]*v % p for (m, s), v in a.items() if m[c] % p}
O = (0, 0, 0); E = [tuple(int(k == c) for k in range(3)) for c in range(3)]
lam = lambda i: {(O, 1 << i): 1}
one = {(O, 0): 1}; J = [{(e, 0): 1} for e in E]

B = []
for ph in (1, I):
    for j in range(3):
        m = [[0]*4 for _ in range(4)]; a, b = (j+1) % 3, (j+2) % 3; c = ph if ph == 1 else p-I
        m[a][b] = ph; m[b][a] = -ph; m[3][j] = c; m[j][3] = -c; B.append(m)
def quad(m, a, b): return add(*[(m[i][j], mul(lam(a+i), lam(b+j))) for i in range(4) for j in range(4) if m[i][j]])
q4 = inv(4)
# lifted triplet bilinears L[c][a]; component 3 is D349's L^a = i x B^a y/2
L = [[], [], []]
for m in B:
    P, Q = quad(m, 0, 0), quad(m, 4, 4)
    L[0].append(add((q4, P), (q4, Q))); L[1].append(add((I*q4, P), (-I*q4, Q))); L[2].append(add((I*inv(2), quad(m, 0, 4))))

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

def test(chi, i, axis=False, l3=True, sing=False, explicit=False):
    """axis: photon only along direction 3, as if the identity were known for parallel photons alone."""
    h = sum(x*x for x in chi) % p; H = [1, inv(h)]
    for _ in range(6): H.append(H[-1]*H[1] % p)
    cs = [2] if axis else [0, 1, 2]
    Z = [add(*[(x, l) for x, l in zip(chi, L[c])]) for c in range(3)]
    R = add(*[(1, mul(z, z)) for z in Z]); LL = add(*[(1, mul(l, l)) for l in L[2]])
    assert R == add((3, mul(Z[2], Z[2])), (-h*inv(2), LL)), "spin identity"
    U = [d(l, i) for l in L[2]]; A = add(*[(x, u) for x, u in zip(chi, U)])
    # Every function is sum over k of h^-k f_k(chi,J,lambda) with explicit chi derivatives.
    Ra = [add(*[(2, mul(Z[c], L[c][a])) for c in range(3)]) for a in range(6)]
    JJ = add(*[(1, mul(J[c], J[c])) for c in cs]); JZ = add(*[(1, mul(J[c], Z[c])) for c in cs])
    JZa = [add(*[(1, mul(J[c], L[c][a])) for c in cs]) for a in range(6)]
    zero = [{}]*6
    def fn(*t):  # list of (coef, k, f, [df/dchi_a])  ->  value, chi-gradient
        return add(*[(c*H[k], f) for c, k, f, g in t]), [add(*[(c*H[k], g[a]) for c, k, f, g in t],
                    *[(-2*k*c*chi[a]*H[k+1], f) for c, k, f, g in t]) for a in range(6)]
    w, wa = fn((1, 2, JJ, zero), (2, 3, JZ, JZa), (1, 4, R, Ra))
    # dotted charge: J3 d_i + (J1, J2 part) d_{partner} + U_i.d_chi/2 ; partner phase fixed by D w = 0
    par = (i+4) % 8
    def D(F, al=None):
        f, fa = F; o = [(1, mul(J[2], d(f, i)))] + [(inv(2), mul(U[a], fa[a])) for a in range(6)]
        if not axis: o += [(al[0], mul(J[0], d(f, par))), (al[1], mul(J[1], d(f, par)))]
        return add(*o)
    al = None
    if not axis:
        good = [(x, y) for x in (1, p-1, I, p-I) for y in (1, p-1, I, p-I) if not D((w, wa), (x, y))]
        assert len(good) == 1; al = good[0]
    assert not D((w, wa), al), "leading invariance"
    N = [fn((1, 1, JJ, zero)), fn((1, 2, JZ, JZa)), fn((1, 3, R, Ra))]
    cols = [mul(A, add((1, one), (-1, w)))] + [add((-2, D(n, al))) for n in N]    # q+delta, P1, P2, P3
    if explicit:   # truncation trap: P=(2,0,-1), q=delta=0, V1_i = h U_i.d/dchi
        res = add((2, cols[1]), (-1, cols[3]), *[(h, mul(U[a], wa[a])) for a in range(6)])
        return sorted({(sum(j), bin(m).count("1")) for j, m in res}), res == add((2*H[4], mul(R, A)))
    if sing: cols.append(mul(A, mul(JJ, add((H[2], one)))))      # singular source J^2 A_i/h^2
    wl = [d(w, j) for j in range(8)]; wJ = [dJ(w, c) for c in cs]
    J1 = [one]+[J[c] for c in cs]; J2 = J1+[mul(J[a], J[b]) for a in cs for b in cs if a <= b]
    l2 = [mul(lam(a), lam(b)) for a in range(8) for b in range(a)]
    l3s = [mul(lam(a), mul(lam(b), lam(c))) for a in range(8) for b in range(a) for c in range(b)] if l3 else []
    n0 = len(cols)
    cols += [mul(c, x) for c in J2+l2 for x in wl]                       # d/dlambda
    cols += [mul(mul(c, lam(k)), x) for c in J1 for k in range(8) for x in wa]     # d/dchi
    cols += [mul(mul(c, lam(k)), x) for c in J1 for k in range(8) for x in wJ]+[mul(c, x) for c in l3s for x in wJ]   # d/dJ
    keys = sorted({k for c in cols for k in c})
    piv = rref([[c.get(k, 0) for c in cols] for k in keys], len(cols)); z = [0]*(len(cols)-4)
    return forced(piv, [0, 1, -1, 1]+z), forced(piv, [1, 0, 0, 0]+z), [forced(piv, [0]+[int(j == k) for j in range(3)]+z) for k in range(3)], len(cols)-n0

if __name__ == "__main__":
    random.seed(353); pick = lambda: [random.randrange(1, p) for _ in range(6)]
    for i in (random.randrange(4), 4+random.randrange(4)):
        f = test(pick(), i); print(f"triplet J, row {i}, {f[3]} operator columns: I_J forced {f[0]}, q+delta forced {f[1]}, single P forced {f[2]}")
        assert f[0] and f[1] and not any(f[2])
    g = test(pick(), 4, axis=True); print("one axis only: I_J forced", g[0], " q+delta forced", g[1]); assert not g[0] and g[1]
    g = test(pick(), 4, axis=True, l3=False); print("one axis, lambda^3 d/dJ left out (the old test): I_J forced", g[0]); assert g[0]
    s = test(pick(), 5, sing=True); print("triplet, singular source J^2 A/h^2 allowed: I_J forced", s[0]); assert not s[0]
    e = test(pick(), 0, explicit=True)
    print("P=(2,0,-1) with V1=h U.d/dchi fails only in rows (J power, lambda degree):", e[0], " residual +-2RA/h^4:", e[1]); assert e[0] == [(0, 5)] and e[1]
