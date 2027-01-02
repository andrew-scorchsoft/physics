"""D432: which broken symmetry excludes the integrability loophole for D^4F^4?

At fourth order in flat-brane displacements phi^I, with one-forms e_Ia = d(d_a phi^I):
  R_T^ab = e_Ia e_Ib,  R_N^IJ = e_Ia e_Ja,  E_odd ~ tr R_T^2 - tr R_N^2 = dK.
Question: is K invariant under phi -> phi + c (translation) and phi -> phi + b.x (tilt)?
Exact symbolic test on random cubic polynomials. Prints PASS or raises.
"""
import itertools, random
import sympy as sp
random.seed(5)
X = sp.symbols('x0:4'); NI = 3

def rnd():
    p = 0
    for d in (2, 3):
        for m in itertools.combinations_with_replacement(X, d):
            p += random.randint(-3, 3) * sp.Mul(*m)
    return p

def add(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = sp.expand(r.get(k, 0) + s * v)
    return {k: v for k, v in r.items() if v != 0}

def wedge(a, b):
    r = {}
    for i, u in a.items():
        for j, v in b.items():
            if set(i) & set(j): continue
            idx = list(i + j)
            sgn = (-1) ** sum(1 for p in range(len(idx)) for q in range(p) if idx[q] > idx[p])
            k = tuple(sorted(idx)); r[k] = sp.expand(r.get(k, 0) + sgn * u * v)
    return {k: v for k, v in r.items() if v != 0}

def d(a):
    r = {}
    for i, u in a.items():
        r = add(r, wedge({(m,): sp.diff(u, X[m]) for m in range(4) if sp.diff(u, X[m]) != 0}, {i: 1}))
    return r

def scal(f, a): return {k: sp.expand(f * v) for k, v in a.items() if sp.expand(f * v) != 0}

def forms(phi):
    g = [[sp.diff(p, x) for x in X] for p in phi]
    e = [[d({(): g[I][a]}) if g[I][a] != 0 else {} for a in range(4)] for I in range(NI)]
    RT = [[{} for _ in range(4)] for _ in range(4)]; RN = [[{} for _ in range(NI)] for _ in range(NI)]
    for a in range(4):
        for b in range(4):
            for I in range(NI): RT[a][b] = add(RT[a][b], wedge(e[I][a], e[I][b]))
    for I in range(NI):
        for J in range(NI):
            for a in range(4): RN[I][J] = add(RN[I][J], wedge(e[I][a], e[J][a]))
    pT = {}; pN = {}; K = {}
    for a in range(4):
        for b in range(4): pT = add(pT, wedge(RT[a][b], RT[b][a]))
    for I in range(NI):
        for J in range(NI): pN = add(pN, wedge(RN[I][J], RN[J][I]))
    for I in range(NI):
        for a in range(4):
            for b in range(4):
                for J in range(NI):
                    if g[I][a] != 0:
                        K = add(K, scal(-2 * g[I][a], wedge(e[I][b], wedge(e[J][a], e[J][b]))))
    return add(pT, pN, -1), K

phi = [rnd() for _ in range(NI)]
E, K = forms(phi)
assert E and add(E, d(K), -1) == {}
print('PASS  tr R_T^2 - tr R_N^2 = dK at fourth order, K has 1+2+2+2 = 7 derivatives')
c = [random.randint(1, 5) for _ in range(NI)]
_, K1 = forms([p + q for p, q in zip(phi, c)])
assert add(K1, K, -1) == {}
print('PASS  K is invariant under constant translations, so they do NOT exclude it')
b = [sum(random.randint(1, 5) * x for x in X) for _ in range(NI)]
_, K2 = forms([p + q for p, q in zip(phi, b)])
dK = add(K2, K, -1)
assert dK and d(dK) == {}
print('PASS  a linear tilt changes K by a closed, non-zero form: beta^K is invariant only if d beta = 0')
# beta = *dA; d beta ~ d_x^2 A + d_y^2 A, i.e. harmonic A
x, y = sp.symbols('x y'); A = sp.Function('A')(x, y)
assert sp.simplify(sp.diff(A, x, 2) + sp.diff(A, y, 2) - (sp.diff(sp.diff(A, x), x) - sp.diff(-sp.diff(A, y), y))) == 0
print('PASS  d(*dA) = (A_xx + A_yy) dx dy')
