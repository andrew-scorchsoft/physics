"""Clock errors at the signal, for CLOCK.md (direction D266).

  python3 clock.py sim      full state-vector run of the message protocol, S offset 0..M-1
  python3 clock.py sdp3     PPT limits, three parties, M=4, S window 1..4
  python3 clock.py sdp2 n   PPT limits, S reduced to its Fourier reading, M=6, sign n=0,1,2
  python3 clock.py blocks   loss and record error of the random-arc partition, several signs
  python3 clock.py exact    do blocks exist that balance for every common offset?
  python3 clock.py balance  exact against near balance, slow and rough signs
  python3 clock.py bell     packets that are not flat: joint test and messages
Run with OPENBLAS_NUM_THREADS=1.  Labels: x=0 no influence, x=1 sign z.
"""
import sys, itertools
import numpy as np
rng = np.random.default_rng(20261229)

# ---------------------------------------------------------------- signs
def signs(M):
    out = {}
    out['alternating'] = np.array([1, -1] * (M // 2))
    out['two long runs'] = np.array([1] * (M // 2) + [-1] * (M // 2))
    a = np.sign(np.sin(2 * np.pi * (np.arange(M) + .5) * (np.sqrt(5) - 1) / 2) + 1e-12).astype(int)
    i = 0
    while a.sum() != 0:                       # near-periodic, repaired to balance
        if a[i] == np.sign(a.sum()): a[i] *= -1
        i += 1
    out['near-periodic'] = a
    r = np.array([1] * (M // 2) + [-1] * (M // 2)); rng.shuffle(r)
    out['random'] = r
    return out

# ---------------------------------------------------------------- partition
def arcs_partition(M, w, rng):
    """Random partition in Alice's frame. Slots in one block are >= w apart round the circle.
    Triples of arcs; in each triple a random order of three colour groups, never repeating
    the previous arc's group. Slots left over (between w and 4w-1) are blocks of one slot."""
    J = (M - w) // (3 * w)
    blocks, last = [[] for _ in range(3 * w)], -1
    perms = list(itertools.permutations(range(3)))
    for j in range(J):
        p = perms[rng.integers(6)]
        while p[0] == last: p = perms[rng.integers(6)]
        last = p[2]
        for q in range(3):
            s0 = (3 * j + q) * w
            for c, l in zip(rng.permutation(w), range(s0, s0 + w)):
                blocks[p[q] * w + c].append(l)
    return [b for b in blocks if b] + [[l] for l in range(3 * J * w, M)]

def best_partition(z, w, shifts, K, steps=20000, rng=rng):
    """Annealed search: K colours, equal colours >= w apart, least mean loss over the shifts."""
    M = len(z); shifts = list(shifts)
    col = np.array([l % K for l in range(M)])
    if (M % K) and (M % K) < w:                      # mend the seam greedily
        for l in range(M - (M % K), M):
            bad = {col[(l + d) % M] for d in range(-w + 1, w) if d}
            free = [c for c in range(K) if c not in bad]
            if not free: return None
            col[l] = free[0]
    Z = np.array([[z[(l - g) % M] for g in shifts] for l in range(M)])
    S = np.zeros((K, len(shifts))); n = np.zeros(K)
    for l in range(M): S[col[l]] += Z[l]; n[col[l]] += 1
    f = lambda c: (S[c] ** 2).mean() / n[c] if n[c] else 0.
    cur = sum(f(c) for c in range(K)); best = cur; bc = col.copy()
    def ok(l, c, skip): return all(col[(l + d) % M] != c or (l + d) % M == skip for d in range(-w + 1, w) if d)
    for it in range(steps):
        if best < 1e-12: break
        T = .3 * (1 - it / steps) ** 2 + 1e-4
        a, b = rng.integers(M), rng.integers(M); ca, cb = col[a], col[b]
        swap = rng.random() < .7
        if ca == cb: continue
        if swap and not (ok(a, cb, b) and ok(b, ca, a)): continue
        if not swap and not ok(a, cb, -1): continue
        old = f(ca) + f(cb); Sa, Sb, na, nb = S[ca].copy(), S[cb].copy(), n[ca], n[cb]
        S[ca] -= Z[a]; S[cb] += Z[a]; n[ca] -= 1; n[cb] += 1
        if swap: S[cb] -= Z[b]; S[ca] += Z[b]; n[cb] -= 1; n[ca] += 1
        new = f(ca) + f(cb)
        if new <= old or rng.random() < np.exp(-(new - old) / T):
            col[a] = cb
            if swap: col[b] = ca
            cur += new - old
            if cur < best - 1e-12: best, bc = cur, col.copy()
        else: S[ca], S[cb], n[ca], n[cb] = Sa, Sb, na, nb
    out = [list(np.nonzero(bc == c)[0]) for c in range(K)]
    out = [b for b in out if b]
    for b in out:
        for x, y in itertools.combinations(b, 2): assert min((x - y) % M, (y - x) % M) >= w
    return out

def score(z, blocks, shifts):
    """1-G for each common offset g (Alice reads slot+g) and the mean record error."""
    M = len(z)
    loss = np.array([sum((z[(np.array(b) - g) % M].sum()) ** 2 / len(b) for b in blocks) / M for g in shifts])
    err = sum(2 * (len(b) - 1) / len(b) for b in blocks) / M
    return loss, err

# ---------------------------------------------------------------- full simulation
def run_state(psi, M, blocks, r0, w):
    """All steps on a tensor psi[S,A,B]. Returns dict {(guess, a, b): prob}. Nobody uses s, g or h.
    Kept to: S operator, Alice operator, Bob operator, messages."""
    out = {}
    F = np.exp(-2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / np.sqrt(M)
    phiS = np.tensordot(F, psi, axes=(1, 0))                # S reads its Fourier label q and says it
    for q in range(M):
        X = phiS[q]
        if np.linalg.norm(X) < 1e-13: continue
        for B in blocks:                                    # Alice says which block (her own frame)
            n = len(B); B = np.array(B)
            XB = X[B, :]
            if np.linalg.norm(XB) < 1e-13: continue
            for r in range(r0, r0 + w):                     # Bob reads r=h-g alone
                Y = XB[:, (B + r) % M] if n > 0 else None    # rows: Alice slot, cols: Bob slot
                if np.linalg.norm(Y) < 1e-13: continue
                Fn = np.exp(-2j * np.pi * np.outer(np.arange(n), np.arange(n)) / n) / np.sqrt(n)
                V = Fn @ Y                                  # Alice's Fourier reading in the block
                for t in range(n):
                    # phases known from q and t.  S gave exp(-2 pi i q slot/M), Alice exp(-2 pi i t pos/n)
                    v = V[t] * np.exp(2j * np.pi * (q * B / M + t * np.arange(n) / n))
                    f = np.ones(n) / np.sqrt(n)
                    v0 = f * (f @ v); v1 = v - v0           # flat or not
                    for guess, u in ((0, v0), (1, v1)):
                        for k in range(n):
                            key = (guess, int(B[k]), int((B[k] + r) % M))
                            out[key] = out.get(key, 0) + abs(u[k]) ** 2
    return out

def sim():
    M, wB = 12, 2
    print('Full simulation, M=12, Bob window 2. Offsets of S: 0, 1, 5, 11.')
    for wA in (1, 2):
        w = wA + wB - 1; r0 = -(wA - 1)
        for name, z in signs(M).items():
            blocks = best_partition(z, w, range(wA), 3)
            tot = 0; Gs, eA, eB = [], [], []
            for s in (0, 1, 5, 11):
                G = []; ea = []; eb = []
                for g in range(wA):
                    for h in range(wB):
                        p = []
                        for x in (0, 1):
                            psi = np.zeros((M, M, M), complex)
                            for i in range(M):
                                psi[(i + s) % M, (i + g) % M, (i + h) % M] = (z[i] if x else 1) / np.sqrt(M)
                            o = run_state(psi, M, blocks, r0, w)
                            tot = max(tot, abs(sum(o.values()) - 1))
                            p.append(sum(v for k, v in o.items() if k[0] == 1))
                        G.append(p[1] - p[0])
                        for i in range(M):
                            psi = np.zeros((M, M, M), complex)
                            psi[(i + s) % M, (i + g) % M, (i + h) % M] = 1
                            o = run_state(psi, M, blocks, r0, w)
                            ea.append(sum(v for k, v in o.items() if k[1] != (i + g) % M))
                            eb.append(sum(v for k, v in o.items() if k[2] != (i + h) % M))
                Gs.append(np.mean(G)); eA.append(np.mean(ea)); eB.append(np.mean(eb))
            L, e = score(z, blocks, range(wA))
            print(f' wA={wA} {name:14s} G {min(Gs):.6f}..{max(Gs):.6f} over s (formula {1-L.mean():.6f}); '
                  f'errors A {min(eA):.6f}..{max(eA):.6f} B {min(eB):.6f}..{max(eB):.6f} (formula {e:.6f}); norm {tot:.1e}')

# ---------------------------------------------------------------- semidefinite programmes
def solve(M, parties, law, z, delta=None, exact=False, verbose=False):
    """PPT limit. Elements E[x,a,b], a and b the values the rows return. Blocks by relative labels.
    law: dict (s,g,h)->prob; for two parties s is ignored (S has read its Fourier label).
    delta given: largest G. exact: least mean error with G=1."""
    import clarabel, scipy.sparse as sp
    iu = [(j, k) for j in range(M) for k in range(j, M)]
    tri = [(j, k) for k in range(M) for j in range(k + 1)]     # clarabel order
    pos = {}
    for n, (j, k) in enumerate(iu): pos[j, k] = pos[k, j] = n
    nt = len(iu); secs = list(itertools.product(range(M), repeat=parties - 1)); sid = {d: n for n, d in enumerate(secs)}
    ne = 2 * M * M; ns = len(secs); N = ne * ns * nt
    var = lambda e, d, j, k: (e * ns + sid[d]) * nt + pos[j, k]
    maps = []                                                 # list of functions block,(j,k)->sector,(j,k)
    if parties == 2:
        maps = [lambda b, j, k: b, lambda b, j, k: ((b[0] - j - k) % M,)]
    else:
        maps = [lambda b, j, k: b, lambda b, j, k: ((b[0] - j - k) % M, (b[1] - j - k) % M),
                lambda b, j, k: ((b[0] - j - k) % M, b[1]), lambda b, j, k: (b[0], (b[1] - j - k) % M)]
    R, C, V = [], [], []; row = 0
    # equality: sum of elements = identity
    b = []
    for d in secs:
        for (j, k) in iu:
            for e in range(ne): R.append(row); C.append(var(e, d, j, k)); V.append(1.)
            b.append(1. if j == k else 0.); row += 1
    cones = [None]
    # cost vectors
    p1 = np.zeros(N); p0 = np.zeros(N); err = np.zeros(N)
    for (s, g, h), pr in law.items():
        if parties == 2: d = ((h - g) % M,); lab = lambda i: (i + g) % M; back = lambda j: (j - g) % M
        else: d = ((g - s) % M, (h - s) % M); lab = lambda i: (i + s) % M; back = lambda j: (j - s) % M
        for a in range(M):
            for bb in range(M):
                e1 = M * M + a * M + bb; e0 = a * M + bb
                for (j, k) in iu:
                    m = (1 if j == k else 2) / M * pr
                    zz = z[back(j)] * z[back(k)]
                    p1[var(e1, d, j, k)] += m * zz; p0[var(e1, d, j, k)] += m
                for i in range(M):
                    m = pr / M * (((i + g) % M != a) + ((i + h) % M != bb)) / 2
                    for e in (e0, e1): err[var(e, d, lab(i), lab(i))] += m
    q = -(p1 - p0); extra = []
    if exact:
        extra = [(p1 - p0, 1.)]; q = err
        nz = np.nonzero(p1 - p0)[0]; R += [row] * len(nz); C += list(nz); V += list((p1 - p0)[nz]); b.append(1.); row += 1
    cones = [clarabel.ZeroConeT(row)]
    if not exact:
        nz = np.nonzero(err)[0]; R += [row] * len(nz); C += list(nz); V += list(err[nz]); b.append(delta); row += 1
        cones.append(clarabel.NonnegativeConeT(1))
    for e in range(ne):
        for f in maps:
            for d in secs:
                for (j, k) in tri:
                    R.append(row); C.append(var(e, f(d, j, k), j, k)); V.append(-1. if j == k else -np.sqrt(2)); b.append(0.); row += 1
                cones.append(clarabel.PSDTriangleConeT(M))
    A = sp.csc_matrix((V, (R, C)), shape=(row, N))
    st = clarabel.DefaultSettings(); st.verbose = verbose; st.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((N, N)), q, A, np.array(b), cones, st).solve()
    return (sol.obj_val if exact else -sol.obj_val), str(sol.status)

def window_law(M, wS, wA, wB, common=1):
    """independent flat windows, plus a common offset u added to all three"""
    law = {}
    for s in range(wS):
        for g in range(wA):
            for h in range(wB):
                for u in range(common):
                    k = ((s + u) % M, (g + u) % M, (h + u) % M)
                    law[k] = law.get(k, 0) + 1 / (wS * wA * wB * common)
    return law

def show(r): return '  '.join(f'{v:.4f}' + ('' if st == 'Solved' else '(' + st + ')') for v, st in r)

def sdp3():
    M = 4
    print('Three parties, M=4, PPT. Largest G at mean error 0.1, and least error for G=1.')
    for name, z, cases in (('+-+-', [1, -1, 1, -1], [(1, 2, 1), (1, 2, 4), (2, 2, 1), (2, 2, 2), (2, 2, 4)]),
                           ('++--', [1, 1, -1, -1], [(2, 2, 1), (2, 2, 2), (2, 2, 4)])):
        for wA, wB, wS in cases:
            law = window_law(M, wS, wA, wB)
            print(f' {name} wA={wA} wB={wB} wS={wS}: ' + show([solve(M, 3, law, z, .1), solve(M, 3, law, z, exact=True)]), flush=True)
        law = window_law(M, 1, 2, 2)
        print(f' {name} wA=2 wB=2 S Fourier only: ' + show([solve(M, 2, law, z, .1), solve(M, 2, law, z, exact=True)]), flush=True)

def sdp2():
    print('Two-party programme (S has read its Fourier label), PPT. G at error 0.1, least error for G=1.')
    M = 6
    S = [('+-+-+-', [1, -1] * 3), ('+++---', [1] * 3 + [-1] * 3), ('++-+--', [1, 1, -1, 1, -1, -1])]
    for name, z in (S if len(sys.argv) < 3 else [S[int(sys.argv[2])]]):
        for wA, wB, com in ((1, 1, 1), (1, 1, 6), (1, 2, 1), (1, 2, 2), (1, 2, 6), (2, 2, 1), (3, 3, 1), (6, 6, 1)):
            law = window_law(M, 1, wA, wB, com)
            print(f' {name} wA={wA} wB={wB} common={com}: ' + show([solve(M, 2, law, z, .1), solve(M, 2, law, z, exact=True)]), flush=True)

def blocks():
    """S's clock never enters. w: values h-g can take. Loss = 1-G, worst over ALL common offsets."""
    print('Random-arc partition (the one in the proof), averaged over 40 draws. Columns: M, w, sign,')
    print('worst-offset loss*M/w (proof: at most about 14), error*M/w (proof: at most 6)')
    for w, inv in ((3, 16), (3, 64), (6, 64), (12, 64), (12, 16)):
        M = w * inv; S = signs(M)
        for q in (1, 2, 3, 4):                                   # waves meant to resonate with the arcs
            if M % (2 * q * w) == 0: S[f'wave {q}w'] = np.repeat([1, -1] * (M // (2 * q * w)), q * w)
        for name, z in S.items():
            L = 0; e = 0
            for _ in range(40):
                l, x = score(z, arcs_partition(M, w, rng), range(M)); L = L + l / 40; e += x / 40
            print(f'  {M:4d} {w:3d} {name:14s} {L.max()*M/w:7.2f} {e*M/w:6.2f}')
    print('Searched partition, K colours, common offset inside a window of W slots: loss*M/w, error*M/w')
    for M, w, W, K in ((48, 3, 2, 6), (48, 3, 48, 6), (96, 3, 2, 6), (96, 5, 3, 8), (96, 5, 96, 8), (192, 5, 3, 8)):
        for name, z in signs(M).items():
            b = best_partition(z, w, range(W), K, 20000)
            l, e = score(z, b, range(W)); print(f'  M={M} w={w} W={W} K={K} {name:14s} {l.mean()*M/w:6.3f} {e*M/w:6.2f}')

def exact():
    from scipy.optimize import milp, LinearConstraint, Bounds
    print('Blocks balanced for every common offset in a window of W, slots >= w apart, M=16, random signs')
    M = 16
    for w in (2, 3):
        allb = [b for n in (2, 4, 6, 8) if n * w <= M for b in itertools.combinations(range(M), n)
                if all((b[(i + 1) % n] - b[i]) % M >= w for i in range(n))]
        Bm = np.zeros((len(allb), M))
        for i, b in enumerate(allb): Bm[i, list(b)] = 1
        for W in (1, 2, 3, 4, 6, 8, 16):
            none = full = 0; T = 60; ex = None
            for _ in range(T):
                z = signs(M)['random']
                good = np.ones(len(allb), bool)
                for g in range(W): good &= (Bm @ np.roll(z, g) == 0)
                G = Bm[good]
                if len(G) == 0:
                    none += 1
                    if ex is None: ex = z
                    continue
                r = milp(np.zeros(len(G)), constraints=LinearConstraint(G.T, 1, 1), integrality=np.ones(len(G)), bounds=Bounds(0, 1))
                full += r.status == 0
            print(f'  w={w} W={W:2d}: a perfect partition exists for {full}/{T}, not one block for {none}/{T}'
                  + ('' if ex is None else '  e.g. ' + ''.join('+' if v > 0 else '-' for v in ex)))

def bell():
    N = 420; x = np.arange(N) - (N - 1) / 2; sig = 24.
    amp = lambda d: np.exp(-(x - d) ** 2 / (4 * sig ** 2)) / np.sqrt(np.exp(-x ** 2 / (2 * sig ** 2)).sum())
    def pattern(l):
        if l == 'one flip': return lambda y: np.where(y > 0, 1, -1)
        if l == 'random':
            r = rng.choice([-1, 1], N); return lambda y: np.where(y > 0, r[np.floor(abs(y)).astype(int) % N], -r[np.floor(abs(y)).astype(int) % N])
        return lambda y: np.where(np.floor(y / l) % 2 == 0, 1, -1)
    pats = ['one flip', 96, 48, 24, 12, 4, 'random']
    print('Bell packet, standard deviation 24 slots. Joint test, h-g known, common offset uniform over W slots.')
    print('1-G; last line is the proved ceiling (W^2-1)/(24 sigma^2). Columns W:')
    Ws = [1, 3, 7, 13, 25, 49, 97, 193]; print(' ' * 12, *[f'{W:8d}' for W in Ws])
    for l in pats:
        zf = pattern(l); row = []
        for W in Ws:
            C = np.array([amp(d) for d in range(-(W // 2), W // 2 + 1)]).T
            Z = np.array([amp(d) * zf(x - d) for d in range(-(W // 2), W // 2 + 1)]).T
            row.append(1 - .5 * np.abs(np.linalg.eigvalsh((C @ C.T - Z @ Z.T) / W)).sum())
        print(f'  {str(l):10s}', *[f'{max(v,0):8.4f}' for v in row])
    print('  ceiling   ', *[f'{(W*W-1)/24/sig**2:8.4f}' for W in Ws])
    # fully unknown common offset: only the momentum distributions count
    n = 2 ** 15; X = np.arange(n) - (n - 1) / 2; s = 300.
    a = np.exp(-X ** 2 / (4 * s * s)); a /= np.linalg.norm(a)
    print('Common offset wholly unknown: 1-G = 1-TV of momentum distributions, against pattern scale / width')
    for r in (None, 8, 4, 2, 1, .5, .25):
        z = np.sign(X) if r is None else np.where(np.floor(X / (r * s)) % 2 == 0, 1, -1)
        P, Q = abs(np.fft.fft(a)) ** 2 / n, abs(np.fft.fft(a * z)) ** 2 / n
        print(f'   {"one flip" if r is None else r}: {np.minimum(P, Q).sum():.4f}  (balance {abs((a*a*z).sum()):.1e})')
    # messages
    print('Messages on the bell packet, random-arc partition, 40 draws. th = w*(peak probability)')
    print('  w  W  pattern: loss, error, loss/th, error/th, proved loss 28 th + 5(1-eta^2)')
    N = 1200; x = np.arange(N) - (N - 1) / 2; sig = 80.
    m = (amp(0) ** 2).max()
    for w, W in ((1, 1), (3, 3), (6, 6), (3, 25), (3, 81), (3, 161)):
        for l in ('one flip', 80, 20, 3, 'random'):
            zf = pattern(l); loss = err = 0; ds = np.unique(np.linspace(-(W // 2), W // 2, min(W, 7)).round())
            t = amp(0)
            for _ in range(40):
                bl = arcs_partition(N, w, rng); lab = np.zeros(N, int)
                for i, b in enumerate(bl): lab[b] = i
                q = np.bincount(lab, t * t)
                for d in ds:
                    c = amp(d); z = zf(x - d)
                    f1 = (c * c).sum() - (np.bincount(lab, c * t) ** 2 / q).sum()
                    f2 = (np.bincount(lab, c * t * z) ** 2 / q).sum()
                    tt = t * t / q[lab]
                    loss += (f1 + f2) / 40 / len(ds); err += (c * c * 2 * tt * (1 - tt)).sum() / 40 / len(ds)
            th = w * m; ce = 28 * th + 5 * np.mean([1 - np.exp(-d * d / 4 / sig ** 2) for d in ds])
            print(f'  {w} {W:3d} {str(l):9s} {loss:.4f} {err:.4f}  {loss/th:6.2f} {err/th:5.2f}   {ce:.3f}')

def slow_partition(z, w, W):
    """Exact partition for a sign whose runs all have at least max(W,w) slots. Offsets 0..W-1."""
    M = len(z); V = max(W, w) - 1
    e = [l for l in range(M) if z[l] != z[l - 1]]
    assert min((e[(i + 1) % len(e)] - e[i]) % M for i in range(len(e))) >= max(W, w)
    zone = [[(x + d) % M for x in e] for d in range(V)]
    used = {l for b in zone for l in b}
    plus = [l for l in range(M) if l not in used and z[l] > 0]; minus = [l for l in range(M) if l not in used and z[l] < 0]
    P = len(plus); t = P // w; K = P // t; b = P % t
    cols = [c for j in range(t) for c in range(K + (j < b))]     # t periods of length K or K+1
    rest = [[l for L in (plus, minus) for l, c in zip(L, cols) if c == q] for q in range(K + (b > 0))]
    return zone + rest, V + w * (1 + 1 / t) + 1

def balance():
    """Exact and near balance kept apart, for smooth and rough signs."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.special import gammaln
    from scipy.sparse import csr_matrix, vstack
    print('Slow signs, random run lengths >= max(W,w): exact partition of Statement 5')
    worst = 0; n = 0
    for _ in range(400):
        w, W = rng.integers(1, 9, 2); m = max(w, W); r = 2 * rng.integers(1, 5)
        a = m + rng.integers(0, 3 * m, r // 2); b = m + rng.integers(0, 3 * m, r // 2)
        d = a.sum() - b.sum()
        if d > 0: b[0] += d
        else: a[0] -= d
        z = np.concatenate([np.repeat([1, -1], [x, y]) for x, y in zip(a, b)]); z = np.roll(z, rng.integers(len(z)))
        M = len(z)
        if (M - r * (m - 1)) // 2 < w: continue
        B, cap = slow_partition(z, w, W)
        assert sorted(l for b_ in B for l in b_) == list(range(M))
        assert all(min((x - y) % M, (y - x) % M) >= w for b_ in B for x, y in itertools.combinations(b_, 2))
        l, e = score(z, B, range(W)); assert abs(l).max() < 1e-12 and len(B) <= cap + 1e-9; n += 1
        worst = max(worst, e * M / (w + m))
    print(f'  {n} signs, all exact at every offset, spacing right. Largest error*M/(w+max(W,w)) {worst:.2f}')
    print('Rough (random) signs, w=W. Largest w for which even ONE block balances at all W offsets (integer programme)')
    def exists(z, w):
        M = len(z); rows = [np.roll(z, g) for g in range(w)]
        A = csr_matrix(np.array(rows)); S = csr_matrix(np.array([[1 if (l - a) % M < w else 0 for l in range(M)] for a in range(M)]))
        r = milp(np.zeros(M), constraints=[LinearConstraint(A, 0, 0), LinearConstraint(S, 0, 1), LinearConstraint(np.ones((1, M)), 2, M)],
                 integrality=np.ones(M), bounds=Bounds(0, 1), options=dict(time_limit=8))
        return {0: True, 2: False}.get(r.status)
    def first_moment(M):
        for w in range(1, M):
            tot = -np.inf
            for n in range(2, M // w + 1, 2):       # circular n-sets with spacing >= w: M/(M-n(w-1)) C(M-n(w-1), n)
                a = M - n * (w - 1)
                lg = np.log(M / a) + gammaln(a + 1) - gammaln(n + 1) - gammaln(a - n + 1)
                lg += w * (gammaln(n + 1) - 2 * gammaln(n / 2 + 1) - n * np.log(2)); tot = np.logaddexp(tot, lg)
            if tot < 0: return w - 1
    for M in (16, 24, 36, 48, 64):
        out = []
        for _ in range(6):
            z = signs(M)['random']; w = 1; flag = ''
            while True:
                e = exists(z, w + 1)
                if e is None: flag = '+'; break
                if not e: break
                w += 1
            out.append(f'{w}{flag}')
        print(f'  M={M:3d} sqrt(M)={M**.5:.1f} found {out}  expected number of blocks drops below 1 after w={first_moment(M)}', flush=True)
    print('  expected-number threshold at larger M:', {M: (first_moment(M), round(first_moment(M) / M ** .5, 2)) for M in (256, 1024, 4096, 16384)})
    print('Near balance at the same signs, w=W: loss*M/w of the random-arc partition (mean over offsets, 20 draws)')
    for M in (256, 1024, 4096):
        for w in (int(M ** .5 / 2), int(M ** .5), int(2 * M ** .5), M // 16):
            if M < 8 * w: continue
            S = signs(M); v = {k: np.mean([score(S[k], arcs_partition(M, w, rng), range(0, w, max(1, w // 6)))[0].mean() for _ in range(20)]) * M / w for k in ('two long runs', 'random')}
            print(f'  M={M} w={w}: ' + ', '.join(f'{k} {x:.2f}' for k, x in v.items()))

if __name__ == '__main__':
    globals()[sys.argv[1]]()
