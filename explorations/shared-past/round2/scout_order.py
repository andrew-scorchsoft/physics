"""Small checks for SCOUT-ORDER.md. One process, a few seconds.

Convention: party k gets input i_k = w_k(outputs of the others) and sends o_k = f_k(i_k).
A deterministic classical process is valid when every choice of local functions f
gives exactly one consistent assignment (Tselentis and Baumeler, arXiv 2210.12796, Theorem 1).
"""
import itertools as it, math
import numpy as np
from scipy.optimize import linprog

BITS = (0, 1)
FUN = [(0, 0), (0, 1), (1, 0), (1, 1)]          # one-bit local functions


def valid(w, n):
    """w: list of dicts from full output tuple to input bit."""
    outs = list(it.product(BITS, repeat=n))
    ins = [tuple(w[k][o] for k in range(n)) for o in outs]
    for f in it.product(FUN, repeat=n):
        if sum(all(f[k][i[k]] == o[k] for k in range(n)) for o, i in zip(outs, ins)) != 1:
            return False
    return True


def edge(w, j, k, n):
    """0 never active, 1 active for some outputs of the others, 2 active for all."""
    hits = []
    for o in it.product(BITS, repeat=n):
        if o[j] == 0:
            p = o[:j] + (1,) + o[j + 1:]
            hits.append(w[k][o] != w[k][p])
    return 2 if all(hits) else int(any(hits))


# ---------------------------------------------------------------- 1. three parties, all
n = 3
outs3 = list(it.product(BITS, repeat=3))
tables = list(it.product(BITS, repeat=4))


def comp(k, t):
    others = [x for x in range(3) if x != k]
    return {o: t[2 * o[others[0]] + o[others[1]]] for o in outs3}


count = cyclic = bad = 0
least = 9
for ts in it.product(tables, repeat=3):
    w = [comp(k, ts[k]) for k in range(3)]
    if not valid(w, 3):
        continue
    count += 1
    E = {(j, k): edge(w, j, k, 3) for j in range(3) for k in range(3) if j != k}
    has = False
    for c in [(0, 1), (0, 2), (1, 2), (0, 1, 2), (0, 2, 1)]:
        s = [E[c[a], c[(a + 1) % len(c)]] for a in range(len(c))]
        if min(s) > 0:
            has = True
            cond = s.count(1)
            least = min(least, cond)
            bad += cond < 2
    cyclic += has
print(f"1. valid 3-party binary processes: {count}; with a cycle of influences: {cyclic}")
print(f"   cycles with fewer than two switchable links: {bad}; fewest seen: {least}")

# ---------------------------------------------------------------- 2. four-cycle, three fixed links
outs4 = np.array(list(it.product(BITS, repeat=4)))
code = lambda a, b, c: 4 * a + 2 * b + c
# always-active link: i_{k} = o_{k-1} xor g(two others); 16 choices of g
G = np.array(list(it.product(BITS, repeat=4)))
W = {}
for k in (1, 2, 3):
    prev, oth = k - 1, [x for x in range(4) if x not in (k, k - 1)]
    W[k] = np.array([outs4[:, prev] ^ g[2 * outs4[:, oth[0]] + outs4[:, oth[1]]] for g in G])
T = np.array(list(it.product(BITS, repeat=8)))
w0 = T[:, code(outs4[:, 3], outs4[:, 1], outs4[:, 2])]
active = np.array([any(t[i] != t[i + 4] for i in range(4)) for t in T])
w0 = w0[active]
F = np.array(FUN)
ok = {k: np.array([[F[f][W[k][a]] == outs4[:, k] for a in range(16)] for f in range(4)]) for k in W}
ok0 = np.array([F[f][w0] == outs4[:, 0] for f in range(4)])
alive = np.ones((len(w0), 16, 16, 16), bool)
for f in it.product(range(4), repeat=4):
    p12 = ok[1][f[1]][:, None] & ok[2][f[2]][None]
    p123 = (p12[:, :, None] & ok[3][f[3]][None, None]).reshape(-1, 16)
    tot = ok0[f[0]].astype(np.int16) @ p123.T.astype(np.int16)
    alive &= (tot == 1).reshape(alive.shape)
print(f"2. four-cycles with three always-active links and one sometimes active: "
      f"{alive.size} candidates, {int(alive.sum())} valid")

# ---------------------------------------------------------------- 3. noisy classical three-cycle
# maximise the weakest link strength s (same for all links and contexts) over ALL valid
# stochastic processes P(i|o), including fine-tuned mixtures; sign of each link may depend on context.
ins3 = outs3
idx = {(i, o): 8 * a + b for a, i in enumerate(ins3) for b, o in enumerate(outs3)}
Aeq, beq = [], []
for o in outs3:
    r = np.zeros(65); r[[idx[i, o] for i in ins3]] = 1; Aeq.append(r); beq.append(1)
for f in it.product(FUN, repeat=3):
    r = np.zeros(65)
    for i in ins3:
        r[idx[i, tuple(f[k][i[k]] for k in range(3))]] += 1
    Aeq.append(r); beq.append(1)
best = {}
for nl in (2, 3):
    top = -1
    for signs in it.product((1, -1), repeat=4 * nl):
        if nl == 3 and signs[0] == -1:            # flip symmetry of one input label
            continue
        Aub = []
        q = 0
        for j in range(nl):
            k = (j + 1) % nl
            rest = [x for x in range(3) if x != j]
            for c in it.product(BITS, repeat=2):
                r = np.zeros(65); r[64] = 1
                o0 = [0] * 3; o1 = [0] * 3
                for a, x in enumerate(rest):
                    o0[x] = o1[x] = c[a]
                o1[j] = 1
                for i in ins3:
                    if i[k] == 1:
                        r[idx[i, tuple(o1)]] -= signs[q]; r[idx[i, tuple(o0)]] += signs[q]
                Aub.append(r); q += 1
        # the marginal of i_k cannot depend on o_k, so contexts differing there share a sign
        bad_sign = False
        for j in range(nl):
            k = (j + 1) % nl
            rest = [x for x in range(3) if x != j]
            pos = rest.index(k)
            s = {c: signs[4 * j + a] for a, c in enumerate(it.product(BITS, repeat=2))}
            for c in s:
                d = list(c); d[pos] ^= 1
                bad_sign |= s[c] != s[tuple(d)]
        if bad_sign:
            continue
        c = np.zeros(65); c[64] = -1
        R = linprog(c, A_ub=np.array(Aub), b_ub=np.zeros(len(Aub)), A_eq=np.array(Aeq), b_eq=beq,
                    bounds=[(0, 1)] * 64 + [(None, 1)], method="highs")
        if R.status == 0:
            top = max(top, -R.fun)
    best[nl] = top
print(f"3. largest equal link strength, any valid classical process of three parties: "
      f"2-cycle {best[2]:.6f}, 3-cycle {best[3]:.6f} (a random definite order gives 1/2 and 2/3)")

# same question with three separate strengths: is s1+s2+s3 ever above 2?
top = -1
for sg in it.product((1, -1), repeat=6):
    Aub = []
    for j in range(3):
        k, l = (j + 1) % 3, (j + 2) % 3
        for ok_, ol in it.product(BITS, repeat=2):
            r = np.zeros(67); r[64 + j] = 1
            o = [0] * 3; o[k] = ok_; o[l] = ol
            p = list(o); p[j] = 1
            for i in ins3:
                if i[k] == 1:
                    r[idx[i, tuple(p)]] -= sg[2 * j + ol]; r[idx[i, tuple(o)]] += sg[2 * j + ol]
            Aub.append(r)
    c = np.zeros(67); c[64:] = -1
    R = linprog(c, A_ub=np.array(Aub), b_ub=np.zeros(12), A_eq=np.pad(np.array(Aeq), ((0, 0), (0, 2))),
                b_eq=beq, bounds=[(0, 1)] * 64 + [(0, 1)] * 3, method="highs")
    if R.status == 0:
        top = max(top, -R.fun)
print(f"   largest s1+s2+s3 round a three-cycle: {top:.6f} (conjectured ceiling 2)")

# ---------------------------------------------------------------- 4. redundancy does nothing for three parties
def lugano(o):
    a, b, c = o
    return (c & (1 - b), a & (1 - c), b & (1 - a))


w = [{o: lugano(o)[k] for o in outs3} for k in range(3)]
print(f"4. Lugano process valid: {valid(w, 3)}; always-active links: "
      f"{sum(edge(w, j, k, 3) == 2 for j in range(3) for k in range(3) if j != k)} of 6")
# Majority game. inputs x; majority 0: party k should name x_{k-1}; majority 1: name 1 - x_{k+1}.
def play(R):
    wins = 0
    for x in outs3:
        fixed = [o for o in outs3 if o == x]       # every party outputs its setting
        i = lugano(fixed[0])
        # each lab writes R copies of its input and setting before anything else; all copies agree
        env = [[(i[k], x[k])] * R for k in range(3)]
        guess = [env[k][-1][0] if R else i[k] for k in range(3)]
        maj = sum(x) >= 2
        want = [(x[k - 1] if not maj else 1 - x[(k + 1) % 3]) for k in range(3)]
        wins += guess == want
    return wins / 8


print("   success with R copies of every input and output:", {R: play(R) for R in (0, 1, 10, 1000)})

# ---------------------------------------------------------------- 5. two parties: records on the wire do matter
I2, X, Z = np.eye(2), np.array([[0, 1], [1, 0.]]), np.diag([1., -1])
kr = lambda *a: np.kron(np.kron(np.kron(a[0], a[1]), a[2]), a[3])


def proj(P, s):
    return (I2 + (-1) ** s * P) / 2


def score(al, be, g):
    """Order A1 A2 B1 B2. g multiplies the B1 coherence. Oreshkov-Costa-Brukner strategy."""
    Wm = (np.eye(16) + al * kr(I2, Z, Z, I2) + be * g * kr(Z, I2, X, Z)) / 4
    assert np.linalg.eigvalsh(Wm).min() > -1e-12
    tot = 0
    for a, b, bp in it.product(BITS, repeat=3):
        for x, y in it.product(BITS, repeat=2):
            MA = np.kron(proj(Z, x), proj(Z, a))
            if bp == 1:
                MB = np.kron(proj(Z, y), I2 / 2)
            else:
                MB = np.kron(proj(X, y), proj(Z, b ^ y))
            p = np.trace(Wm @ np.kron(MA, MB)).real
            tot += p * ((x == b) if bp == 0 else (y == a)) / 8
    return tot


print("5. two parties, R records each cutting the coherence of B's input by c = 0.8 (causal limit 0.75)")
for R in (0, 1, 2, 5, 10, 20):
    g = 0.8 ** R
    al = 1 / math.sqrt(1 + g * g)
    s = score(al, g * al, g)
    print(f"   R={R:2d}  success {s:.6f}  formula 1/2+sqrt(1+c^2R)/4 = {0.5 + math.sqrt(1 + g * g) / 4:.6f}")
