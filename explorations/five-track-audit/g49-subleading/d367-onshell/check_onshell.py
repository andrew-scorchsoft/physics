"""First-order (weight-six) deformations of the k=N=1 D(-1)/D3 zero-mode theory with source F.

Everything is linear algebra over GF(P) on rotation-invariant polynomials in
  w^a, v^a (= w-tilde)  doublets, U(1) charge +1,-1, weight 1   (hats: sqrt(g) absorbed)
  m^A, n^A (= mu,mu-tilde) 4 of SU(4), odd, weight 3/2
  x_AB (= chi) 6, weight 1;   l^a_A (= lambda) odd, weight 3/2
  D^ab, F^ab triplets, weight 2;   e^a_A = commuting supersymmetry parameter, weight -1/2 (tracked separately)
Action/g has weight 4 at leading order and weight 6 at first order in alpha'.
No specialist check.
"""
import itertools, sys, time
from collections import defaultdict
P = 2147483629
T0 = time.time()
FAIL = []
def check(name, ok, info=""):
    print(("PASS " if ok else "FAIL ") + name + (("  " + str(info)) if info != "" else ""))
    if not ok: FAIL.append(name)
inv = lambda a: pow(a % P, P - 2, P)

# ---------- variables ----------
V, idx = [], {}
def add(sp, lab, odd, su2, su4, u1):          # su2: list of +-1 (upper=1st index), su4 weights
    idx[(sp,) + lab] = len(V); V.append(dict(sp=sp, lab=lab, odd=odd, su2=su2, su4=su4, u1=u1))
def up(A): return tuple(1 if i == A else 0 for i in range(4))
def neg(t): return tuple(-i for i in t)
def plus(s, t): return tuple(i + j for i, j in zip(s, t))
Z4 = (0,) * 4; S2 = (1, -1)
PAIRS = list(itertools.combinations(range(4), 2)); SYM = [(0, 0), (0, 1), (1, 1)]
for a in range(2): add('w', (a,), 0, S2[a], Z4, 1)
for a in range(2): add('v', (a,), 0, S2[a], Z4, -1)
for A in range(4): add('m', (A,), 1, 0, up(A), 1)
for A in range(4): add('n', (A,), 1, 0, up(A), -1)
for A, B in PAIRS: add('x', (A, B), 0, 0, neg(plus(up(A), up(B))), 0)
for a in range(2):
    for A in range(4): add('l', (a, A), 1, S2[a], neg(up(A)), 0)
for a, b in SYM: add('D', (a, b), 0, S2[a] + S2[b], Z4, 0)
for a, b in SYM: add('F', (a, b), 0, S2[a] + S2[b], Z4, 0)
for a in range(2):
    for A in range(4): add('e', (a, A), 0, S2[a], neg(up(A)), 0)
FIELDS = 'w v m n x l D'.split()
NF = len(V)
for i in range(NF):                                  # markers (antifields) dual to dynamical fields
    d = V[i]
    if d['sp'] in FIELDS: add('*' + d['sp'], d['lab'], 0, -d['su2'], neg(d['su4']), -d['u1'])
star = {i: idx[('*' + V[i]['sp'],) + V[i]['lab']] for i in range(NF) if V[i]['sp'] in FIELDS}
unstar = {j: i for i, j in star.items()}
ODD = [d['odd'] for d in V]
bysp = defaultdict(list)
for i, d in enumerate(V): bysp[d['sp']].append(i)
WT = dict(w=2, v=2, m=3, n=3, x=2, l=3, D=4, F=4)     # twice the weight

# ---------- polynomials: {(bosons sorted, fermions sorted): coeff} ----------
def fsort(seq):
    seq = list(seq); s = 1
    for i in range(1, len(seq)):
        j = i
        while j and seq[j-1] > seq[j]: seq[j-1], seq[j] = seq[j], seq[j-1]; s = -s; j -= 1
        if j and seq[j-1] == seq[j]: return None, 0
    return tuple(seq), s
def mono_mul(p, q):
    f, s = fsort(p[1] + q[1])
    return (None, 0) if s == 0 else ((tuple(sorted(p[0] + q[0])), f), s)
def mul(p, q):
    r = defaultdict(int)
    for a, c in p.items():
        for b, d in q.items():
            k, s = mono_mul(a, b)
            if s: r[k] = (r[k] + s * c * d) % P
    return {k: c for k, c in r.items() if c}
def lin(*tc):
    r = defaultdict(int)
    for c, p in tc:
        for k, d in p.items(): r[k] = (r[k] + c * d) % P
    return {k: c for k, c in r.items() if c}
def var(*key):
    i = idx[key]; return {((), (i,)) if ODD[i] else ((i,), ()): 1}
def derivation(p, act, odd):                          # left derivation, act[i] = polynomial image
    r = defaultdict(int)
    for (b, f), c in p.items():
        for i in set(b):
            im = act.get(i)
            if im:
                l = list(b); l.remove(i); n = b.count(i)
                for (b2, f2), d in im.items():
                    ff, s = fsort(f2 + f)
                    if s: k = (tuple(sorted(tuple(l) + b2)), ff); r[k] = (r[k] + s * n * c * d) % P
        for j, i in enumerate(f):
            im = act.get(i)
            if im:
                sg = (-1) ** j if odd else 1
                for (b2, f2), d in im.items():
                    ff, s = fsort(f[:j] + f2 + f[j+1:])
                    if s: k = (tuple(sorted(b + b2)), ff); r[k] = (r[k] + sg * s * c * d) % P
    return {k: c for k, c in r.items() if c}
def dleft(p, i):
    r = defaultdict(int)
    for (b, f), c in p.items():
        if ODD[i]:
            if i in f: j = f.index(i); r[(b, f[:j] + f[j+1:])] += c * (-1) ** j
        elif i in b:
            l = list(b); l.remove(i); r[(tuple(l), f)] += c * b.count(i)
    return {k: c % P for k, c in r.items() if c % P}

# ---------- rotation generators (raising) ----------
def tensor_var(sp, lab):                              # handles symmetric / antisymmetric labels
    base = sp.strip('*')
    if base == 'x':
        A, B = lab
        if A == B: return None, 0
        return (idx[(sp, A, B)], 1) if A < B else (idx[(sp, B, A)], -1)
    if base in 'DF': return idx[(sp,) + tuple(sorted(lab))], 1
    return idx[(sp,) + lab], 1
def raising():
    ops = []
    for g in range(4):                                # g=0: su2; g=1..3: su4 simple roots
        act = {}
        for i in range(NF):
            d = V[i]; sp = d['sp']; im = defaultdict(int)
            slots = {'w': 'a', 'v': 'a', 'm': 'U', 'n': 'U', 'x': 'LL', 'l': 'aL', 'D': 'aa', 'F': 'aa', 'e': 'aL'}[sp]
            for s, t in enumerate(slots):
                lab = list(d['lab']); c = 0
                if t == 'a' and g == 0 and lab[s] == 1: lab[s] = 0; c = 1
                if t == 'U' and g and lab[s] == g: lab[s] = g - 1; c = 1
                if t == 'L' and g and lab[s] == g - 1: lab[s] = g; c = -1
                if c:
                    j, sg = tensor_var(sp, tuple(lab))
                    if sg: im[j] += c * sg
            if im: act[i] = {(((), (j,)) if ODD[j] else ((j,), ())): c % P for j, c in im.items() if c}
        for i in star:                                # dual action: E(phi*_j) = - sum_i M_{ij} phi*_i, E phi_i = M_ij... 
            im = defaultdict(int)
            for k in star:
                for (b, f), c in act.get(k, {}).items():
                    if (b + f)[0] == i: im[((star[k],), ())] -= c
            if im: act[star[i]] = {k: c % P for k, c in im.items()}
        ops.append(act)
    return ops
RAISE = raising()

# ---------- linear algebra mod P (sparse rows) ----------
def echelon(rows):
    piv = {}
    for r in rows:
        r = dict(r)
        while r:
            k = min(r)
            if k in piv:
                c = r[k]
                for q, d in piv[k].items():
                    t = (r.get(q, 0) - c * d) % P
                    if t: r[q] = t
                    else: r.pop(q, None)
            else:
                c = inv(r[k]); piv[k] = {q: d * c % P for q, d in r.items()}; break
    return piv
def rank(rows): return len(echelon(rows))
def relations(vecs):
    """all linear relations sum c_i vecs_i = 0; returns list of {i:c}"""
    piv, rel = {}, []
    for i, r in enumerate(vecs):
        r = dict(r); t = {i: 1}
        while r:
            k = min(r)
            if k in piv:
                c = r[k]; row, tr = piv[k]
                for q, d in row.items():
                    z = (r.get(q, 0) - c * d) % P
                    if z: r[q] = z
                    else: r.pop(q, None)
                for q, d in tr.items():
                    z = (t.get(q, 0) - c * d) % P
                    if z: t[q] = z
                    else: t.pop(q, None)
            else:
                c = inv(r[k]); piv[k] = ({q: d * c % P for q, d in r.items()}, {q: d * c % P for q, d in t.items()}); break
        else: rel.append(t)
    return rel

def weightvec(i): d = V[i]; return (d['su2'],) + d['su4'] + (d['u1'],)
W = [weightvec(i) for i in range(len(V))]
_cache = {}
def halves(sp, n):
    key = (sp, n)
    if key not in _cache:
        it = itertools.combinations(bysp[sp], n) if ODD[bysp[sp][0]] else itertools.combinations_with_replacement(bysp[sp], n)
        d = defaultdict(list)
        for c in it: d[tuple(map(sum, zip(*[W[i] for i in c]))) if c else (0,) * 6].append(c)
        _cache[key] = d
    return _cache[key]
def monomials(block):
    cur = {(0,) * 6: [((), ())]}
    for sp, n in block:
        new = defaultdict(list); odd = ODD[bysp[sp][0]]
        for t, L in cur.items():
            for u, M in halves(sp, n).items():
                k = tuple(i + j for i, j in zip(t, u))
                new[k] += [((b, f + c) if odd else (b + c, f)) for b, f in L for c in M]
        cur = new
    out = []
    for t, L in cur.items():                          # SU(4) weights: defined modulo (1,1,1,1)
        if t[0] == 0 and t[5] == 0 and len(set(t[1:5])) == 1: out += [(tuple(sorted(b)), tuple(sorted(f))) for b, f in L]
    return out
_inv = {}
def invariants(block):
    block = tuple((s, n) for s, n in block if n)
    if block not in _inv:
        ms = monomials(block); vecs = []
        for m in ms:
            v = {}
            for g, act in enumerate(RAISE):
                for k, c in derivation({m: 1}, act, 0).items(): v[(g,) + k] = c
            vecs.append(v)
        _inv[block] = [{ms[i]: c for i, c in r.items()} for r in relations(vecs)]
    return _inv[block]

def blocks(w2, odd, charge=0, F=True):
    """field contents with twice-weight w2, fermion parity, U(1) charge"""
    sps = ['w', 'v', 'x', 'D'] + (['F'] if F else []) + ['m', 'n', 'l']
    def rec(i, left):
        if i == len(sps):
            if left == 0: yield ()
            return
        for n in range(left // WT[sps[i]] + 1):
            for r in rec(i + 1, left - n * WT[sps[i]]): yield ((sps[i], n),) + r
    for b in rec(0, w2):
        d = dict(b)
        if (d['m'] + d['n'] + d['l']) % 2 == odd and d['w'] + d['m'] - d['v'] - d['n'] == charge: yield b

def space(w2, odd=0):
    out = []
    for b in blocks(w2, odd):
        for p in invariants(b): out.append((b, p))
    return out
CH = dict(w=1, v=-1, m=1, n=-1, x=0, l=0, D=0)
def vfields(shift2, xi=False):
    """equivariant vector fields raising twice-weight by shift2 (markers rightmost); xi: linear in parameter, odd"""
    out = []
    for sp in FIELDS:
        w2 = WT[sp] + shift2
        if w2 < 0: continue
        par = (ODD[bysp[sp][0]] + (1 if xi else 0)) % 2
        for b in blocks(w2, par, CH[sp]):
            ext = b + ((('e', 1),) if xi else ()) + (('*' + sp, 1),)
            for p in invariants(ext): out.append((sp, b, p))
    return out

# ---------- leading action and supersymmetry ----------
def dot(p1, p2): return lin((1, mul(p1[0], p2[1])), (-1, mul(p1[1], p2[0])))
w = [var('w', a) for a in range(2)]; v = [var('v', a) for a in range(2)]
m = [var('m', A) for A in range(4)]; n = [var('n', A) for A in range(4)]
l = [[var('l', a, A) for a in range(2)] for A in range(4)]
e = [[var('e', a, A) for a in range(2)] for A in range(4)]
def ten(sp, A, B):
    j, s = tensor_var(sp, (A, B)); return {((j,), ()): s % P} if s else {}
def perm_sign(p): return fsort(p)[1]
def xhat(A, B):
    r = {}
    for C, E in PAIRS:
        if len({A, B, C, E}) == 4: r = lin((1, r), (perm_sign((A, B, C, E)), ten('x', C, E)))
    return r
pf = lin((1, mul(ten('x', 0, 1), ten('x', 2, 3))), (-1, mul(ten('x', 0, 2), ten('x', 1, 3))), (1, mul(ten('x', 0, 3), ten('x', 1, 2))))
rho = dot(v, w)
def quad(sp, a, b):                                   # T^{ab} a_a b_b, lower index via epsilon
    r = {}; low = lambda u: [u[1], lin((-1, u[0]))]
    A_, B_ = low(a), low(b)
    for i in range(2):
        for j in range(2): r = lin((1, r), (1, mul(ten(sp, i, j), mul(A_[i], B_[j]))))
    return r
def sq(s, t):                                         # epsilon-epsilon contraction s.t
    r = {}
    for i in range(2):
        for j in range(2): r = lin((1, r), ((-1) ** (i + j), mul(ten(s, i, j), ten(t, 1 - i, 1 - j))))
    return r
def add_all(L):
    r = {}
    for p in L: r = lin((1, r), (1, p))
    return r
Qact = {}
for a in range(2):
    Qact[idx[('w', a)]] = add_all(mul(e[A][a], m[A]) for A in range(4))
    Qact[idx[('v', a)]] = add_all(mul(e[A][a], n[A]) for A in range(4))
for A in range(4):
    Qact[idx[('m', A)]] = add_all(mul(xhat(A, B), dot(e[B], w)) for B in range(4))
    Qact[idx[('n', A)]] = lin((-1, add_all(mul(xhat(A, B), dot(e[B], v)) for B in range(4))))
for A, B in PAIRS: Qact[idx[('x', A, B)]] = lin((1, dot(e[A], l[B])), (-1, dot(e[B], l[A])))
def Dxi(a, A):                                         # (D-F)^{ab} e_b
    r = {}
    for b, s in ((0, 1), (1, -1)):                     # e_0 = e^1, e_1 = -e^0
        r = lin((1, r), (s, mul(lin((1, ten('D', a, b)), (-1, ten('F', a, b))), e[A][1 - b])))
    return r
for a in range(2):
    for A in range(4): Qact[idx[('l', a, A)]] = Dxi(a, A)
Q = lambda p: derivation(p, Qact, 1)
terms = [mul(pf, rho),
         add_all(mul(ten('x', A, B), mul(n[A], m[B])) for A in range(4) for B in range(4)),
         add_all(mul(dot(l[A], w), n[A]) for A in range(4)),
         add_all(mul(dot(l[A], v), m[A]) for A in range(4)),
         lin((1, quad('D', v, w)), (-1, quad('F', v, w)))]
rel = relations([Q(t) for t in terms])
check("component action invariant for all eight charges at F!=0; unique", len(rel) == 1 and len(rel[0]) == 5)
Sh = lin(*[(c, terms[i]) for i, c in rel[0].items()])
S0 = lin((1, Sh), (1, sq('D', 'D')))
check("Q S0 = 0", not Q(S0))
dS = {i: dleft(S0, i) for i in star}
def act_on_S0(p):                                     # V = V^phi d_phi: marker -> dS0/dphi
    r = defaultdict(int)
    for (b, f), c in p.items():
        j = next(i for i in b if i in unstar); l_ = list(b); l_.remove(j)
        for (b2, f2), d in dS[unstar[j]].items():
            ff, s = fsort(f + f2)
            if s: k = (tuple(sorted(tuple(l_) + b2)), ff); r[k] = (r[k] + s * c * d) % P
    return {k: c for k, c in r.items() if c}
def div(p):                                            # superdivergence (even V)
    r = defaultdict(int)
    for (b, f), c in p.items():
        j = next(i for i in b if i in unstar); i = unstar[j]; l_ = list(b); l_.remove(j)
        for k, d in dleft({(tuple(l_), f): c}, i).items(): r[k] = (r[k] + (-d if ODD[i] else d)) % P
    return {k: c for k, c in r.items() if c}

if __name__ == '__main__':
    A6 = space(12); print("weight-6 invariants", len(A6), "blocks", len({b for b, _ in A6}), time.time() - T0)
    tab = defaultdict(int)
    for b, _ in A6: tab[b] += 1
    for b, c in sorted(tab.items(), key=lambda t: (dict(t[0])['w'] + dict(t[0])['m'], t[0])):
        d = dict(b); print("  k=%d %s : %d" % (d['w'] + d['m'], ' '.join(s + str(k) for s, k in b if k), c))
    V2 = vfields(4); print("V", len(V2), time.time() - T0)
    T2 = vfields(5, True); print("T", len(T2), time.time() - T0)
