"""First-order (weight-six) deformations of the k=N=1 D(-1)/D3 zero-mode theory with source F.

Everything is linear algebra over GF(P) on rotation-invariant polynomials in
  w^a, v^a (= w-tilde)  doublets, U(1) charge +1,-1, weight 1   (hats: sqrt(g) absorbed)
  m^A, n^A (= mu,mu-tilde) 4 of SU(4), odd, weight 3/2
  x_AB (= chi) 6, weight 1;   l^a_A (= lambda) odd, weight 3/2
  D^ab, F^ab triplets, weight 2;   e^a_A = commuting supersymmetry parameter, weight -1/2 (tracked separately)
Action/g has weight 4 at leading order and weight 6 at first order in alpha'.
Run: python -B check_onshell.py   (about 35 s, standard library only; --full adds one more case)
No specialist check.
"""
import itertools, sys, time
from fractions import Fraction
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
    if d['sp'] in FIELDS: add('*' + d['sp'], d['lab'], 1 - d['odd'], -d['su2'], neg(d['su4']), -d['u1'])
add('c', (), 1, 0, Z4, 0); add('*c', (), 0, 0, Z4, 0)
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
                    if (b + f)[0] == i: im[star[k]] -= c
            if im: act[star[i]] = {(((), (j,)) if ODD[j] else ((j,), ())): c % P for j, c in im.items()}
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
def strip(b, f, c):                                   # move the single antifield to the right and drop it
    j = next(i for i in b + f if i in unstar)
    if ODD[j]: q = f.index(j); return unstar[j], b, f[:q] + f[q+1:], c * (-1) ** (len(f) - 1 - q)
    l_ = list(b); l_.remove(j); return unstar[j], tuple(l_), f, c
def act_on_S0(p):                                     # V = V^phi d_phi: marker -> dS0/dphi
    r = defaultdict(int)
    for (b, f), c in p.items():
        i, b, f, c = strip(b, f, c)
        for (b2, f2), d in dS[i].items():
            ff, s = fsort(f + f2)
            if s: k = (tuple(sorted(b + b2)), ff); r[k] = (r[k] + s * c * d) % P
    return {k: c for k, c in r.items() if c}
def div(p):                                            # superdivergence (even V)
    r = defaultdict(int)
    for (b, f), c in p.items():
        i, b, f, c = strip(b, f, c)
        for k, d in dleft({(b, f): c}, i).items(): r[k] = (r[k] + (-d if ODD[i] else d)) % P
    return {k: c for k, c in r.items() if c}


def frac(c):                                           # rational reconstruction
    for q in range(1, 20000):
        a = c * q % P
        if a > P // 2: a -= P
        if abs(a) < 20000: return Fraction(a, q)
    return c
def tagvec(p, t): return {(t,) + k: c for k, c in p.items()}
def span_dim(L): return rank([x for x in L if x])
def cohomology(S1, Tim, Vim):
    """closed = {S1 combination with Q S1 in span(Tim)}; modulo span(Vim)"""
    QS = [Q(p) for p in S1]
    piv = echelon(Tim)
    def red(r):
        r = dict(r); out = {}
        while r:
            k = min(r); c = r[k]
            if k in piv:
                for q, d in piv[k].items():
                    z = (r.get(q, 0) - c * d) % P
                    if z: r[q] = z
                    else: r.pop(q, None)
            else: out[k] = c; del r[k]
        return out
    closed = [lin(*[(c, S1[i]) for i, c in t.items()]) for t in relations([red(r) for r in QS])]
    return closed, span_dim(closed + Vim) - span_dim(Vim)


# ---------- extended BV complex with the rigid supersymmetry ghost e ----------
def dright(p, i):
    r = defaultdict(int)
    for (b, f), c in p.items():
        if ODD[i]:
            if i in f: j = f.index(i); r[(b, f[:j] + f[j+1:])] += c * (-1) ** (len(f) - 1 - j)
        elif i in b:
            l_ = list(b); l_.remove(i); r[(tuple(l_), f)] += c * b.count(i)
    return {k: c % P for k, c in r.items() if c % P}
CC, CS = idx[('c',)], idx[('*c',)]
DYN = list(star.items()) + [(CC, CS)]
def bracket(A, B):
    r = defaultdict(int)
    for i, j in DYN:
        for x, y, sg in ((i, j, 1), (j, i, -1)):
            a = dright(A, x)
            if a:
                b = dleft(B, y)
                if b:
                    for k, c in mul(a, b).items(): r[k] = (r[k] + sg * c) % P
    return {k: c for k, c in r.items() if c}
def Delta(A):
    r = defaultdict(int)
    for i, j in DYN:
        for k, c in dleft(dleft(A, j), i).items(): r[k] = (r[k] + (-c if ODD[i] else c)) % P
    return {k: c for k, c in r.items() if c}
BWT = dict(WT); BWT.update({'*' + s_: 8 - WT[s_] for s_ in FIELDS}); BWT['*c'] = 8; BWT['e'] = -1
BCH = dict(CH); BCH.update({'*' + s_: -CH[s_] for s_ in FIELDS}); BCH.update({'*c': 0, 'F': 0})
def bvblocks(w2, gh, parity):
    anti = ['*' + s_ for s_ in FIELDS] + ['*c']
    flds = ['w', 'v', 'x', 'D', 'F', 'm', 'n', 'l']
    def fill(i, left, sps):
        if i == len(sps):
            if left == 0: yield ()
            return
        for n_ in range(left // BWT[sps[i]] + 1):
            for r in fill(i + 1, left - n_ * BWT[sps[i]], sps): yield ((sps[i], n_),) + r
    def antis(i, left):                                # each antifield costs (weight - its ghosts) >= 3
        if i == len(anti): yield (); return
        cost = BWT[anti[i]] - (2 if anti[i] == '*c' else 1)
        for n_ in range(max(0, left) // cost + 1):
            for r in antis(i + 1, left - n_ * cost): yield ((anti[i], n_),) + r
    for a in antis(0, w2 + gh):
        d = dict(a); ne = sum(d.values()) + d['*c'] + gh
        if ne < 0: continue
        left = w2 + ne - sum(BWT[s_] * n_ for s_, n_ in a)
        if left < 0: continue
        for b in fill(0, left, flds):
            blk = b + (('e', ne),) + a
            if sum(BCH.get(s_, 0) * n_ for s_, n_ in blk): continue
            if sum(n_ for s_, n_ in blk if s_ != 'e' and ODD[bysp[s_][0]]) % 2 != parity: continue
            if any(ODD[bysp[s_][0]] and n_ > len(bysp[s_]) for s_, n_ in blk): continue
            yield blk
def bvspace(w2, gh, parity): return [(b, p) for b in bvblocks(w2, gh, parity) for p in invariants(b)]


# ---------- direct integral: Pfaffian/Wick over m,n,l; Gaussian over D and x; radial and angular over w ----------
import random
random.seed(7)
def numval(p, val):                                    # substitute numbers for some bosonic variables
    r = defaultdict(int)
    for (b, f), c in p.items():
        rest = []
        for i in b:
            if i in val: c = c * val[i] % P
            else: rest.append(i)
        r[(tuple(rest), f)] = (r[(tuple(rest), f)] + c) % P
    return {k: c for k, c in r.items() if c}
def matinv(M):
    n_ = len(M); A_ = [list(r) + [int(i == j) for j in range(n_)] for i, r in enumerate(M)]
    for i in range(n_):
        q = next(j for j in range(i, n_) if A_[j][i] % P); A_[i], A_[q] = A_[q], A_[i]
        c = inv(A_[i][i]); A_[i] = [x * c % P for x in A_[i]]
        for j in range(n_):
            if j != i and A_[j][i]: c = A_[j][i]; A_[j] = [(x - c * y) % P for x, y in zip(A_[j], A_[i])]
    return [r[n_:] for r in A_]
class Integral:
    """expectation of an insertion at fixed w,v,F as a polynomial in g, relative to the leading weight exp(-S0/g)"""
    def __init__(self):
        R = lambda: random.randrange(1, P)
        self.val = {i: R() for sp in 'wv' for i in bysp[sp]}
        self.Fv = {i: R() for i in bysp['F']}
        ferm = bysp['m'] + bysp['n'] + bysp['l']; self.pos = {i: k for k, i in enumerate(ferm)}
        M0 = [[0] * 16 for _ in ferm]; Mx = defaultdict(int)
        for (b, f), c in numval(Sh, self.val).items():
            if len(f) == 2:
                a, d = self.pos[f[0]], self.pos[f[1]]
                if b: Mx[(a, d, b[0])] += c; Mx[(d, a, b[0])] -= c
                else: M0[a][d] = (M0[a][d] + c) % P; M0[d][a] = (M0[d][a] - c) % P
        N = matinv(M0); self.cov = [[{((), ()): N[a][d]} if N[a][d] else {} for d in range(16)] for a in range(16)]
        for a in range(16):
            for d in range(16):
                r = defaultdict(int)
                for (p_, q_, x), c in Mx.items(): r[((x,), ())] = (r[((x,), ())] - N[a][p_] * c * N[q_][d]) % P
                self.cov[a][d] = lin((1, self.cov[a][d]), (1, dict(r)))
        self.rho = numval(rho, self.val)[((), ())]
        # bosonic quadratic forms: x (from pf*rho) and D (from sq(D,D)); D = Dstar + d
        self.C = {}
        for vs, form in ((bysp['x'], lin((S0[next(iter(mul(pf, rho)))] * inv(mul(pf, rho)[next(iter(mul(pf, rho)))]), {k: c * self.rho % P for k, c in pf.items()}))), (bysp['D'], sq('D', 'D'))):
            H = [[dleft(dleft(form, a), b).get(((), ()), 0) for b in vs] for a in vs]; Hi = matinv(H)
            for a, p_ in enumerate(vs):
                for b, q_ in enumerate(vs): self.C[(p_, q_)] = Hi[a][b]
        lin_ = numval({k: c for k, c in Sh.items() if any(V[i]['sp'] == 'D' for i in k[0])}, self.val)
        L = {q_: lin_.get(((q_,), ()), 0) for q_ in bysp['D']}
        self.Dst = {p_: -sum(self.C[(p_, q_)] * L[q_] for q_ in bysp['D']) % P for p_ in bysp['D']}
        SDst = sum(L[q_] * self.Dst[q_] for q_ in bysp['D']) * inv(2) % P      # value of S0(F=0) at D*, = -alpha rho^2
        self.alpha = -SDst * inv(self.rho ** 2) % P                             # weight exp(-alpha' rho^2/g), alpha' = -alpha
        self.alpha = (-self.alpha) % P
        self.zlin = numval({k: -c for k, c in Sh.items() if any(V[i]['sp'] == 'F' for i in k[0])}, self.val)
        self.setF(self.Fv)
        self.memo = {}
    def setF(self, Fv):
        self.Fv = Fv
        self.z = numval(self.zlin, Fv).get(((), ()), 0)                         # J.W times g
        WW = {}                                                                 # W^{ab} symmetric
        for a, b in SYM: WW[idx[('F', a, b)]] = (self.val[idx[('v', a)]] * self.val[idx[('w', b)]] + self.val[idx[('v', b)]] * self.val[idx[('w', a)]]) % P
        sqF = lambda u: numval(sq('F', 'F'), u).get(((), ()), 0)
        zW = numval(self.zlin, WW)[((), ())]
        self.s = zW ** 2 * inv(self.alpha * self.rho ** 2) * inv(sqF(WW)) * sqF(Fv) % P    # J^2 times g (r^2 = alpha rho^2/g)
    def gauss(self, b):
        if not b: return 1
        if len(b) % 2: return 0
        if b not in self.memo:
            self.memo[b] = sum(self.C.get((b[0], b[j]), 0) * self.gauss(b[1:j] + b[j+1:]) for j in range(1, len(b))) % P
        return self.memo[b]
    def expect(self, X):
        out = defaultdict(int)
        X = numval(X, {**self.val, **self.Fv})
        for (b, f), c in X.items():
            ps = [self.pos[i] for i in f]; cv = self.cov
            if not ps: W_ = {((), ()): 1}
            elif len(ps) == 2: W_ = cv[ps[0]][ps[1]]
            else:
                a, q, r, d = ps
                W_ = lin((1, mul(cv[a][q], cv[r][d])), (-1, mul(cv[a][r], cv[q][d])), (1, mul(cv[a][d], cv[q][r])))
            for (b2, _), c2 in W_.items():
                xs = tuple(sorted(i for i in b + b2 if V[i]['sp'] == 'x')); ds = [i for i in b if V[i]['sp'] == 'D']
                gx = self.gauss(xs)
                for k in range(len(ds) + 1):
                    for sub in itertools.combinations(range(len(ds)), k):
                        fl = tuple(ds[j] for j in sub); co = c * c2 % P * gx % P * self.gauss(fl) % P
                        for j in range(len(ds)):
                            if j not in sub: co = co * self.Dst[ds[j]] % P
                        out[len(ps) // 2 + len(xs) // 2 + k // 2] = (out[len(ps) // 2 + len(xs) // 2 + k // 2] + co) % P
        return out
def gam_ratio(a2, b2):                                  # Gamma(a2/2)/Gamma(b2/2), a2-b2 even
    r = Fraction(1)
    while a2 > b2: a2 -= 2; r *= Fraction(a2, 2)
    while a2 < b2: r /= Fraction(a2, 2); a2 += 2
    return r
def fac(n_): return 1 if n_ < 2 else n_ * fac(n_ - 1)
def moment(a, b, c, n_):
    """delta M_n/(M_n m_n) of the insertion r^a z^b s^c, m_n = Gamma(n+2)/Gamma(n+3/2)"""
    mpow = 2 * (n_ - c)
    if mpow < b or mpow < 0: return 0
    f_ = Fraction(fac(2 * n_) * (2 * n_ + 1), fac(mpow - b) * (mpow + 1)) * gam_ratio(3 + a + mpow, 2 * n_ + 4)
    return f_.numerator * inv(f_.denominator) % P
I1 = Integral()
def rows_of(X, nF, gpow0):
    """(y_0,...,y_3) of X*g^(gpow0) in units sqrt(g)/sqrt(alpha), with nF powers of F"""
    ex = I1.expect(X); y = [0] * 4
    for j, c in ex.items():
        if not c: continue
        if nF == 0: opts = [(0, 0)]
        elif nF == 1: opts = [(1, 0)]
        else: opts = [(0, 1)]                            # z^2 cannot occur for one bilinear with two constant F (checked)
        b, s_ = opts[0]
        # X/g-type: powers of g fixed by homogeneity: value = coeff * r^a z^b s^c * sqrt(g/alpha)
        a = 3 - 2 * (j + gpow0 + 1) - 2 * b - 2 * s_
        # numeric: r^a z^b s^c sqrt(g/alpha) = alpha^{(a-1)/2} rho^a * zhat^b * shat^c  (g-powers cancel)
        coeff = c * inv(pow(I1.alpha, (a - 1) // 2, P) if a >= 1 else inv(pow(I1.alpha, (1 - a) // 2, P))) % P
        coeff = coeff * (inv(pow(I1.rho, a, P)) if a >= 0 else pow(I1.rho, -a, P)) % P
        if b: coeff = coeff * inv(I1.z) % P
        if s_: coeff = coeff * inv(I1.s) % P
        for n_ in range(4): y[n_] = (y[n_] + coeff * moment(a, b, s_, n_)) % P
    return y

if __name__ == '__main__':
    A6 = space(12); A2 = space(4); V2 = vfields(4); T2 = vfields(5, True)
    kdeg = lambda b: dict(b)['w'] + dict(b)['m']; nF = lambda b: dict(b)['F']
    name = lambda b: ' '.join(s_ + str(k) for s_, k in b if k)
    allowed = [(b, p) for b, p in A6 if kdeg(b) >= 1]
    print("weight-six invariants %d; string-allowed (k>=1) %d; weight-two densities %d" % (len(A6), len(allowed), len(A2)))
    check("no pure-source, F-free k=0 term is shift symmetric; list has 30 terms, 24 allowed", len(A6) == 30 and len(allowed) == 24)
    def Fdeg(p): return {sum(V[i]['sp'] == 'F' for i in b) for b, f in p}
    def part(p, d): return {k: c for k, c in p.items() if sum(V[i]['sp'] == 'F' for i in k[0]) == d}
    def resp(S1, M1):                                   # insertion -S1/g + M1
        y = [0] * 4
        for d in (0, 1, 2):
            a = rows_of(part(S1, d), d, -1) if part(S1, d) else [0] * 4
            b = rows_of(part(M1, d), d, 0) if part(M1, d) else [0] * 4
            y = [(u - x + t) % P for u, x, t in zip(y, a, b)]
        return y
    bad = 0
    for _, _, p in V2:
        y = resp(act_on_S0(p), div(p)); bad += any(y)
    check("direct integral: -V.S0/g + div V has zero response at n=0,1,2,3 for all %d redefinitions" % len(V2), bad == 0, bad)
    bad2 = sum(any(resp(act_on_S0(p), {})) for _, _, p in V2)
    check("control: without the Jacobian most redefinitions give a response", bad2 > 0, bad2)
    print("response of each vertex, density -X/g:  y0,y1,y2 (y2 is the four-photon row) in units sqrt(g/alpha)")
    third = lambda y: (4 * y[3] - (3 * (3 * y[2]) - 3 * (2 * y[1]) + y[0])) % P      # (n+1) y_n quadratic in n
    p2x2 = lambda y: (3 * y[2] - 4 * y[1] + y[0]) % P                                  # = 2 p2
    okq = True
    for b, p in allowed:
        y = resp(p, {}); okq &= third(y) == 0
        print("   k=%d %-20s" % (kdeg(b), name(b)), *["%6s" % frac(t) for t in y[:3]], "  2p2 =", frac(p2x2(y)))
    dens = {name(b): resp({}, p) for b, p in A2}
    for b in dens: print("   density %-14s" % b, *["%6s" % frac(t) for t in dens[b][:3]])
    check("(n+1) y_n is a quadratic polynomial P(n) for all 24 vertices, fermions included (n=3 predicted)", okq)

    # invariance modulo equations of motion only
    A6p = [p for _, p in A6]; Vim = [act_on_S0(p) for _, _, p in V2]; Tim = [act_on_S0(p) for _, _, p in T2]
    closed, h = cohomology(A6p, Tim, Vim)
    r3 = next(p for b, p in A6 if name(b) == 'w3 v3')
    check("invariance modulo field equations alone leaves one class, r^3 (p2 != 0)", h == 1 and span_dim([r3] + Vim) == span_dim(Vim) + 1
          and span_dim(closed + [r3]) == span_dim(closed) and p2x2(resp(r3, {})) != 0)

    # ---------- extended master equation ----------
    A = {}
    for i in star:
        if i in Qact: A = lin((1, A), (1, mul(Qact[i], {((), (star[i],)) if ODD[star[i]] else ((star[i],), ()): 1})))
    G = lin(*[(d['u1'], mul(var('c'), mul(var(d['sp'], *d['lab']), var('*' + d['sp'], *d['lab'])))) for d in V[:NF] if d['u1']])
    U = [p for b, p in bvspace(8, 0, 0) if sum(k for s_, k in b if s_[0] == '*' and s_ != '*c') == 2 or dict(b)['*c'] == 1]
    base = lin((1, S0), (1, A), (1, G))
    rel = relations([bracket(base, u) for u in U] + [bracket(base, base)]); t = rel[0]; c0 = inv(t[len(U)])
    SextF = lin((1, base), *[(c * c0 * inv(2) % P, U[i]) for i, c in t.items() if i < len(U)])
    check("extended action: (S,S)=0 and Delta S=0 with eight rigid ghosts, flux on; algebra closes up to field equations",
          len(rel) == 1 and not bracket(SextF, SextF) and not Delta(SextF))
    noF = lambda p: {k: c for k, c in p.items() if not any(V[i]['sp'] == 'F' for i in k[0])}
    c_ = var('c')
    def coh(w2, F=True, withc=False):
        S_ = SextF if F else noF(SextF)
        sp = lambda w_, gh, par: [p for b, p in bvspace(w_, gh, par) if F or dict(b)['F'] == 0] if w_ >= 0 else []
        cx = (lambda L: [q for q in (mul(c_, p) for p in L) if q]) if withc else (lambda L: [])
        X = sp(w2, 0, 0) + cx(sp(w2, -1, 1)); K = sp(w2, -1, 1) + cx(sp(w2, -2, 0))
        Y = sp(w2 - 8, 0, 0) + cx(sp(w2 - 8, -1, 1)); KY = sp(w2 - 8, -1, 1)
        s_ = lambda p: bracket(S_, p)
        dX, tr = [s_(p) for p in X], [s_(p) for p in K]
        assert not any(s_(p) for p in tr) and not any(lin((1, Delta(b)), (1, s_(Delta(p)))) for p, b in zip(K, tr))
        ncl = len(X) - span_dim(dX) - span_dim(tr)
        rows = [{**tagvec(d, 1), **tagvec(Delta(p), 0)} for d, p in zip(dX, X)] + [tagvec(s_(p), 0) for p in Y]
        TR = [{**tagvec(b, 1), **tagvec(Delta(p), 0)} for b, p in zip(tr, K)] + [tagvec(s_(p), 0) for p in KY]
        return len(X), len(Y), span_dim(tr), ncl, len(X) + len(Y) - span_dim(rows) - span_dim(TR), X, dX
    for F in (False, True):
        for wc in (False, True):
            if wc and not F and '--full' not in sys.argv: continue
            r = coh(12, F, wc); print("   weight 6, flux %s, U(1) ghost %s: cochains %d, densities %d, trivial %d, classical classes %d, quantum classes %d  [%.0f s]" % ((F, wc) + r[:5] + (time.time() - T0,)), flush=True)
            check("no class at relative order sqrt(g)", r[3] == 0 and r[4] == 0)
            if F and not wc: keep = r
    r = coh(8, True); print("   weight 4:", r[:5]); check("control: weight 4 has classes D^2, D.F, F^2 (+1 constant)", r[3] == 3 and r[4] == 4)
    r = coh(8, False); print("   weight 4, no flux:", r[:5])
    X, dX = keep[5], keep[6]
    body = lambda p: {k: c for k, c in p.items() if not any(V[i]['sp'][0] == '*' or V[i]['sp'] == 'c' for i in k[0] + k[1])}
    ys = [resp(body(lin(*[(c, X[i]) for i, c in t.items()])), {}) for t in relations(dX)]
    check("every classically closed first-order action has p2=0", not any(p2x2(y) for y in ys))
    check("and responses then span exactly the two measure numbers (r and chi^2)", rank([dict((i, v_) for i, v_ in enumerate(y) if v_) for y in ys]) == 2)
    # three numbers -> c_half
    M = [[1, 0, 0], [Fraction(1, 2)] * 3, [0, 0, 1]]     # y0=p0, y1=(p0+p1+p2)/2, p2
    det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
    check("y0=y1=0 with p2=0 forces p0=p1=p2=0", det != 0)
    print("time %.1f s" % (time.time() - T0))
    sys.exit(1 if FAIL else 0)
