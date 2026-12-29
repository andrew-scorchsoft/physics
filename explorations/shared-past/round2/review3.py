"""Referee's own check of MESSAGES.md and STABILITY.md. Built from the words of the
notes; imports none of their scripts. Run: OPENBLAS_NUM_THREADS=1 python review3.py  (about a minute)

A transcript is a tuple of local matrices (K_S, K_A, K_B[, K_C]). After its matrix a holder
reads its register in the slot basis and returns that slot. With Gram matrices K^dag K:
  P(transcript | packet x)  = (1/M) sum_ij z_i^x z_j^x prod(Gram_ij)
  P(transcript, A right | labels) = product of diagonals, with |<a|K_A|a>|^2 for A.
"""
import itertools as it, math, time
import numpy as np

rng = np.random.default_rng(20261229)
T0 = time.time()
F2 = lambda d: 4 * d * (1 - d)


def dco(G, s):
    return 1 - ((s - 2 + math.sqrt(1 + G) + math.sqrt(max(0, 1 - G))) / s) ** 2


def signs(M):
    return np.r_[np.ones(M // 2), -np.ones(M // 2)]


def ket(M, i):
    v = np.zeros(M, complex); v[i] = 1
    return v


def score(M, runs, z, full=False):
    """runs = list of (weight, (K_S, K_A, ...)). Returns signed total variation, table of
    errors err[holder][s, a, b, ...], and how far the instrument is from complete."""
    w = np.array([r[0] for r in runs])
    K = [np.array([r[1][p] for r in runs]) for p in range(len(runs[0][1]))]
    n = len(K)
    gram = [np.einsum('tji,tjk->tik', k.conj(), k, optimize=True) for k in K]
    had = np.prod(gram, axis=0)
    X = [w * np.einsum('i,tij,j->t', v, had, v).real / M for v in (np.ones(M), z)]
    G = .5 * abs(X[0] - X[1]).sum()
    diag = [np.einsum('tii->ti', g).real for g in gram]
    ok = [abs(np.einsum('tii->ti', k)) ** 2 for k in K]
    let = 'sabc'[:n]
    ein = 't,' + ','.join('t' + c for c in let) + '->' + let
    tot = np.einsum(ein, w, *diag, optimize=['einsum_path', tuple(range(n + 1))] if n < 4 else True)
    err = [np.einsum(ein, w, *[diag[q] - ok[q] if q == p else diag[q] for q in range(n)], optimize=True)
           for p in range(1, n)]
    bad = abs(tot - 1).max()
    # full operator completeness on every joint state: act on a random vector
    if full:
        v = rng.normal(size=(M,) * n) + 1j * rng.normal(size=(M,) * n)
        out = np.zeros_like(v)
        for c in np.array_split(np.arange(len(w)), max(1, len(w) // 200)):
            y = np.broadcast_to(v, (len(c),) + v.shape)
            for p in range(n):
                y = np.moveaxis(np.einsum('tij,tj...->ti...', gram[p][c], np.moveaxis(y, p + 1, 1)), 1, p + 1)
            out += np.tensordot(w[c], y, 1)
        bad = max(bad, abs(out - v).max())
    return G, err, bad, max(abs(X[0].sum() - 1), abs(X[1].sum() - 1))


def reads(M, setA, setB):
    return [(1., (np.eye(M, dtype=complex), np.outer(ket(M, a), ket(M, a)), np.outer(ket(M, b), ket(M, b))))
            for a in setA for b in setB]


# ------------------------------------------------------------------ Protocol 1
def protocol1(M, y, pairs):
    runs, om = [], np.exp(2j * np.pi / M)
    for P, Q in it.product(pairs, repeat=2):
        if P != Q:
            runs += reads(M, P, Q)
    for P in pairs:
        for k, l in (P, P[::-1]):
            ek, el = ket(M, k), ket(M, l)
            KA = (np.outer(ek, ek) + math.sqrt(y) * np.outer(el, el)) / math.sqrt(1 + y)
            yes = np.outer(ek, ek) + math.sqrt(y) * np.outer(el, el)
            no = math.sqrt(1 - y) * np.outer(el, el)
            for a, b in it.product(P, repeat=2):              # "no": both read exactly
                ea, eb = ket(M, a), ket(M, b)
                runs.append((1., (np.eye(M, dtype=complex), np.outer(ea, ea) @ KA, np.outer(eb, eb) @ no)))
            for f in range(M):                                # "yes": S reads in the Fourier basis
                bra = om ** (-f * np.arange(M)) / math.sqrt(M)
                KS = np.outer(ket(M, 0), bra)
                undo = np.diag(bra.conj() * math.sqrt(M))     # B removes S's reported phase
                for sa, sb in it.product((1, -1), repeat=2):
                    A = np.outer(ek, ek + sa * el) / math.sqrt(2) @ KA
                    B = np.outer(ek, ek + sb * el) / math.sqrt(2) @ undo @ yes
                    runs.append((1., (KS, A, B)))
    return runs


def pairings(M):
    h = M // 2
    return [[(i, h + p[i]) for i in range(h)] for p in it.permutations(range(h))]


def worst(err):
    """equal-label and unequal-label worst error, over holders, S's label free."""
    n = err[0].ndim - 1
    eq = ne = 0
    for lab in it.product(range(err[0].shape[0]), repeat=n):
        v = max(e[(slice(None),) + lab].max() for e in err)
        if len(set(lab)) == 1: eq = max(eq, v)
        else: ne = max(ne, v)
    return eq, ne


print("1. Protocol 1, average over every pairing")
for M, ys in [(4, (1 / 9, .5, 1.)), (6, (1 / 3, .1)), (8, (.25, 1.)), (12, (1 / 6,))]:
    z = signs(M)
    for y in ys:
        allp = pairings(M); acc = None; bad = 0
        for j, P in enumerate(allp):
            G, e, c, c2 = score(M, protocol1(M, y, P), z, full=(M < 12 or j == 0)) if M < 12 or j < 25 else (G, None, 0, 0)
            bad = max(bad, c, c2)
            if e is None: break
            acc = [x + 0 for x in e] if acc is None else [p + q for p, q in zip(acc, e)]
            assert abs(G - 2 * y / (1 + y)) < 1e-10
        if M == 12:     # every pairing is a relabelling of the first: average that table over all 720
            base = score(M, protocol1(M, y, allp[0]), z)[1]; acc = [np.zeros((M,) * 3) for _ in e or base]
            for j, P in enumerate(allp):
                rel = np.r_[np.arange(M // 2), [q[1] - 0 for q in sorted(P)]]
                inv = np.argsort(rel)
                for a, b in zip(acc, base): a += b[np.ix_(inv, inv, inv)]
        eq, ne = worst([a / len(allp) for a in acc])
        assert abs(eq - y * y / (1 + y)) < 1e-10 and abs(ne - 2 / M * y / (1 + y)) < 1e-10 and bad < 1e-9
        print(f"  M={M:2d} y={y:.4f} G={G:.5f} equal={eq:.5f} unequal={ne:.5f} M*delta={M*max(eq,ne):.5f}"
              f"  2-holder cap={M/2*F2(max(eq,ne)):.4f}  completeness {bad:.0e}")
print(f"  [{time.time()-T0:.0f}s]")


# ------------------------------------------------------------------ Protocol 2
def psi_vectors(G, block, z, M):
    s = len(block); zb = z[block]
    c = [np.ones(s) / math.sqrt(s), zb / math.sqrt(s)]
    R = np.eye(s) - sum(np.outer(v, v) for v in c)
    W = [[math.sqrt(1 + G), math.sqrt(1 - G)], [math.sqrt(1 - G), math.sqrt(1 + G)]]
    out = {}
    for g in (0, 1):
        for k in range(s):
            v = (R[:, k] + sum(W[g][x] * c[x] * c[x][k] for x in (0, 1))) / math.sqrt(2)
            full = np.zeros(M, complex); full[block] = v
            out[g, k] = full
    return out


def protocol2(M, G, blocks, z, n=2):
    runs, om = [], np.exp(2j * np.pi / M)
    I = np.eye(M, dtype=complex)
    for Bs in it.product(range(len(blocks)), repeat=n):
        if len(set(Bs)) > 1:
            for lab in it.product(*[blocks[b] for b in Bs]):
                runs.append((1., (I,) + tuple(np.outer(ket(M, a), ket(M, a)) for a in lab)))
    for B in blocks:
        s = len(B); psi = psi_vectors(G, B, z, M); os_ = np.exp(2j * np.pi / s)
        four = []
        for h in range(s):
            v = np.zeros(M, complex); v[B] = os_ ** (-h * np.arange(s)) / math.sqrt(s); four.append(v)
        for t in range(n):
            for f in range(M):
                bs = om ** (-f * np.arange(M)) / math.sqrt(M)
                for hs in it.product(range(s), repeat=n - 1):
                    phase = bs * math.sqrt(M)
                    for h in hs: phase = phase * np.where(four[h] == 0, 1, four[h] * math.sqrt(s))
                    for (g, k), v in psi.items():
                        ek = ket(M, B[k])
                        Ks = [np.outer(ek, four[h]) for h in hs]
                        Ks.insert(t, np.outer(ek, v.conj() * phase.conj()))
                        runs.append((1 / n, (np.outer(ket(M, 0), bs),) + tuple(Ks)))
    return runs


def partitions(M, sizes):
    """balanced partitions, uniform over assignments, blocks ordered by the list of sizes."""
    h = M // 2
    def rec(rest, sz):
        if not sz: yield []; return
        for c in it.combinations(rest, sz[0] // 2):
            for r in rec([x for x in rest if x not in c], sz[1:]): yield [list(c)] + r
    plus, minus = list(rec(list(range(h)), sizes)), list(rec(list(range(h, M)), sizes))
    for p in plus:
        for q in minus: yield [a + b for a, b in zip(p, q)]


def exact_table(M, G, sizes, n):
    """average of the error table over all partitions, by relabelling one brute-force table."""
    z = signs(M); first = next(partitions(M, sizes))
    g, e, bad, c2 = score(M, protocol2(M, G, first, z, n), z, full=(n == 2 and M <= 8))
    order = sum(first, []); acc = [np.zeros_like(x) for x in e]; cnt = 0; probes = 0
    L = list(partitions(M, sizes))
    for j, P in enumerate(L):
        rel = np.empty(M, int); rel[order] = sum(P, []); inv = np.argsort(rel)
        ix = np.ix_(*[inv] * (n + 1))
        for a, b in zip(acc, e): a += b[ix]
        if j in (len(L) // 3, len(L) - 1) and M <= 8 and n == 2:   # relabelling checked by brute force
            chk = score(M, protocol2(M, G, P, z, n), z)[1]
            probes = max(probes, max(abs(c - b[ix]).max() for c, b in zip(chk, e)))
        cnt += 1
    assert probes < 1e-10
    return g, [a / cnt for a in acc], max(bad, c2)


def predicted(M, G, sizes):
    d = [dco(G, s) for s in sizes]
    eq = sum(s / M * x for s, x in zip(sizes, d))
    ne = sum((s / M) ** 2 * (1 + x) / 2 for s, x in zip(sizes, d))
    return eq, ne


print("2. Protocol 2, average over every balanced partition")
for M, G, sizes, n in [(4, 1., (2, 2), 2), (4, 1., (4,), 2), (6, 1., (2, 4), 2), (6, .5, (2, 4), 2), (8, 1., (4, 4), 2),
                       (8, .5, (4, 4), 2), (12, 1., (4, 4, 4), 2), (12, 1., (6, 6), 2), (12, .3, (4, 4, 4), 2),
                       (4, 1., (2, 2), 3), (6, 1., (2, 4), 3), (6, .5, (2, 4), 3)]:
    g, e, bad = exact_table(M, G, sizes, n)
    eq, ne = worst(e); a, b = predicted(M, G, sizes)
    assert abs(g - G) < 1e-9 and bad < 1e-9 and abs(eq - a) < 1e-9
    lim = b if n == 2 else sum((s / M) ** 2 for s in sizes)
    assert ne <= lim + 1e-9
    print(f"  M={M:2d} n={n} sizes={sizes} G={g:.4f} equal={eq:.5f} unequal={ne:.5f} (limit {lim:.5f})"
          f"  completeness {bad:.0e}  [{time.time()-T0:.0f}s]")

TAB = {q: worst(exact_table(12, 1., q, 2)[1]) for q in ((4, 4, 4), (6, 6))}
lam = min((max(u * a + (1 - u) * b for a, b in zip(TAB[4, 4, 4], TAB[6, 6])), u) for u in np.linspace(0, 1, 2001))
print(f"  M=12, public coin between the two block plans (4,4,4 with weight {lam[1]:.3f}): G=1 at delta={lam[0]:.4f}")

print("3. Best certain test by Protocol 2, n=2, block sizes differing by at most 2")
def best(M):
    N = M // 2; out = []
    for c in range(1, min(N, int(.8 * M ** .5) + 2) + 1):    # more blocks than this only raises the equal-label error
        if c < .5 * M ** .5 - 2: continue
        q, r = divmod(N, c)
        mix = [(2 * q + 2, r), (2 * q, c - r)]
        eq = sum(k * a / M * dco(1, a) for a, k in mix)
        ne = sum(k * (a / M) ** 2 * (1 + dco(1, a)) / 2 for a, k in mix)
        out.append((max(eq, ne), c, 2 * q, r))
    return min(out)
def note(M):
    return min(max(dco(1, s), s / 2 / M * (1 + dco(1, s))) for s in range(2, min(M, int(5 * M ** .5) + 2) + 1, 2) if M % s == 0)
for M in (4, 6, 8, 12, 16, 32, 64, 100, 256, 1024, 4096, 2 ** 16, 2 ** 20, 10 ** 6 + 2):
    d, c, s, r = best(M)
    eqn = note(M)
    print(f"  M={M:8d}: {c} blocks of {s}{'/'+str(s+2) if r else ''}: delta={d:.5f}, delta*sqrt(M)={d*M**.5:.3f};"
          f" equal blocks only {eqn:.5f} ({eqn*M**.5:.3f}){', no useful divisor' if eqn*M**.5 > 5 else ''}")
r = max((best(M)[0] * M ** .5, M) for M in range(4, 3000, 2))
print(f"  largest delta*sqrt(M) for even 4<=M<3000: {r[0]:.3f} at M={r[1]};"
      f" for M>=1000: {max(best(M)[0]*M**.5 for M in range(1000,3000,2)):.3f}")
gap = [M for M in range(4, 5000, 2) if not any((M // 2 - b * (h + 1)) % h == 0 and M // 2 >= b * (h + 1)
       for h in [math.ceil(math.sqrt(M) / 2 - 1e-12)] for b in range(M // 2 // (h + 1) + 1))]
print(f"  M<5000 where s=2ceil(sqrt(M)/2) and s+2 cannot tile M: {gap}")

print("4. Labels chosen after the coins are seen (one shared pair or block)")
for M, G in [(4, .2), (8, .2), (8, 1.)]:
    z = signs(M); y = G / (2 - G)
    e1 = worst(score(M, protocol1(M, y, pairings(M)[0]), z)[1])
    e2 = worst(score(M, protocol2(M, G, next(partitions(M, (4,) * (M // 4))), z), z)[1])
    print(f"  M={M} G={G}: Protocol 1 worst error {max(e1):.4f} (G/2={G/2:.2f}); Protocol 2, blocks of 4, {max(e2):.4f}")


# ------------------------------------------------------------------ star packet
print("5. Star packet by messages")
def star(N, e, svecs, undo_first=True):
    # undo_first: Bob removes S's phases and Alice's signs before anything else. The note does not say so;
    # without it the third outcome does not complete his instrument.
    M = N + 1; om = np.exp(2j * np.pi / M); runs = []
    J = np.zeros((M, M)); J[1:, 1:] = 1 / N
    light = np.eye(M); light[0, 0] = 0
    e2 = 1 / (N - 1)
    fs = range(M) if len(svecs) > 1 else (0,)
    for f in fs:
        ph = om ** (-f * np.arange(M))
        for s in svecs:
            KA = np.zeros((M, M), complex); KA[0, 0] = 1
            for i in range(1, M): KA[i, i] = math.sqrt(1 - e); KA[0, i] = s[i - 1] * math.sqrt(e)
            for sg in (1, -1):
                KB = np.zeros((M, M), complex); KB[0, 0] = sg * ph[0].conj()
                for i in range(1, M):
                    KB[i, i] = math.sqrt(1 - e2); KB[0, i] = (ph[i] * s[i - 1]).conj() * math.sqrt(e2)
                runs.append((1 / len(svecs) / 4 * M / len(fs) if len(fs) == 1 else 1 / len(svecs) / 4,
                             (np.outer(ket(M, 0), ph / math.sqrt(M)), KA, KB)))
            K3 = np.zeros((M, M), complex); K3[0, 0] = 1
            K3 += math.sqrt(1 + e2) * (light - J)
            if undo_first: K3 = K3 @ np.diag((ph * np.r_[1, s]).conj())
            runs.append((1 / len(svecs) / 2 * M / len(fs) if len(fs) == 1 else 1 / len(svecs) / 2,
                         (np.outer(ket(M, 0), ph / math.sqrt(M)), KA, K3)))
    return runs

def star_score(N, e, svecs, full, undo_first=True):
    M = N + 1; runs = star(N, e, svecs, undo_first)
    w = np.array([r[0] for r in runs]); K = [np.array([r[1][p] for r in runs]) for p in range(3)]
    gr = [np.einsum('tji,tjk->tik', k.conj(), k, optimize=True) for k in K]
    had = gr[0] * gr[1] * gr[2]; a = np.r_[math.sqrt(.5), np.full(N, math.sqrt(.5 / N))]; b = a.copy(); b[0] *= -1
    X = [w * np.einsum('i,tij,j->t', v, had, v).real for v in (a, b)]
    dg = np.einsum('tii->ti', had).real
    errs = [(w[:, None] * dg * (1 - abs(np.einsum('tii->ti', K[p])) ** 2)).sum(0) for p in (1, 2)]
    comp = score(M, runs, np.ones(M), full=True)[2] if full else abs((w[:, None] * dg).sum(0) - 1).max()
    return .5 * abs(X[0] - X[1]).sum(), errs, comp, np.ptp(dg, axis=1).max(), abs(X[0].sum() - 1)
for N, e in [(4, .3), (5, .5), (6, 1.)]:
    G, E, comp, blind, c2 = star_score(N, e, list(it.product((1, -1), repeat=N)), True)
    Gf = .5 * math.sqrt(N / (N - 1) * e); dm = ((E[0] + E[1]) / 2).max()
    print(f"  N={N} e={e}: G={G:.5f} (formula {Gf:.5f}); mean-of-holders worst slot {dm:.5f}"
          f" (limit {e/2+1/2/(N-1):.5f}); each holder {E[0].max():.4f}, {E[1].max():.4f};"
          f" completeness {comp:.0e}, blind to {blind:.0e}")
    assert abs(G - Gf) < 1e-10 and dm <= e / 2 + .5 / (N - 1) and comp < 1e-9 and blind < 1e-9 and c2 < 1e-9
print(f"  read literally (no undoing before the third outcome) completeness fails by"
      f" {star_score(4, .3, list(it.product((1, -1), repeat=4)), True, False)[2]:.2f}")
for N in (100, 400):      # one sign pattern and one Fourier outcome: the rest are relabelled by phases
    G, E, comp, blind, c2 = star_score(N, 4 / N, [rng.choice([1, -1], N)], False)
    d = ((E[0] + E[1]) / 2).max(); act = .5 * (E[0] + E[1])[1:].mean() / 2
    print(f"  N={N} e=4/N: G={G:.5f} delta_wc={d:.5f} ratio={G/d:.3f} (0.4 sqrt N={.4*N**.5:.2f});"
          f" if delta is the worse holder, no role swap: {G/max(E[0].max(),E[1].max()):.2f};"
          f" Theorem A allows {2*(1+N**.5)*act/G:.2f} x G")

# ------------------------------------------------------------------ Theorem A attack
print("6. Theorem A")
import torch
torch.manual_seed(20261229); torch.set_num_threads(1); torch.set_default_dtype(torch.float64)
def attack(M, p, R, iters=1200, batch=300):
    """largest [r_m - X_m] / sum p q e over single product branches, all batch starts at once."""
    p = torch.tensor(p); D = M + 1     # one spare level: a reading outside every label
    par = [torch.randn(batch, M, D, 2, requires_grad=True) for _ in range(2)]
    C = torch.randn(batch, M, 2, requires_grad=True); lq = torch.randn(batch, M, requires_grad=True)
    with torch.no_grad():
        for a in par: a *= .1; a[:, range(M), range(M), 0] += 1
    opt = torch.optim.Adam(par + [C, lq], lr=.02)
    for _ in range(iters):
        q = torch.exp(math.log(R) * torch.tanh(lq))         # q ratio at most R^2
        V = [torch.view_as_complex(a / a.pow(2).sum((-1, -2), keepdim=True).sqrt()) for a in par]
        c = torch.view_as_complex(C / C.pow(2).sum(-1, keepdim=True).sqrt())   # S's vectors: phases of one level
        gA, gB = [torch.einsum('bix,bjx->bij', v.conj(), v) for v in V]
        amp = torch.sqrt(p * q).to(torch.complex128) * c
        X = torch.einsum('bi,bij,bij,bj->b', amp.conj(), gA, gB, amp).real
        e = sum(1 - V[h][:, range(M), range(M)].abs() ** 2 for h in (0, 1)) / 2
        ratio = ((p * q).sum(-1) - X) / ((p * q * e).sum(-1) + 1e-9)
        (-ratio.sum()).backward(); opt.step(); opt.zero_grad()
    with torch.no_grad():
        w = torch.sqrt(p * q); kap = (w.max(-1).values / w.min(-1).values)
        slack = (2 * (1 + kap) - ratio); j = int(slack.argmin())
    return ratio[j].item(), 2 * (1 + kap[j].item()), slack.min().item()
for M, p, R in [(2, [.5, .5], 1.), (4, [.25] * 4, 1.), (4, [.25] * 4, 1.5), (3, [.7, .2, .1], 1.), (6, [.5] + [.1] * 5, 1.),
                (9, [.5] + [1 / 16] * 8, 1.3)]:
    a, b, s = attack(M, p, R)
    print(f"  M={M} p0={p[0]:.2f} R={R}: tightest branch ratio {a:.3f} against {b:.3f}; least slack {s:.4f}")
    assert s > -1e-6
worstgap = 9
for _ in range(500):      # complete random message protocols S -> A -> B, small damage, references allowed
    M = int(rng.integers(2, 5)); eps = 10 ** rng.uniform(-3, 0)
    def inst(k):
        A = np.concatenate([np.eye(M) * rng.normal() + eps * (rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))) for _ in range(k)])
        U, S, V = np.linalg.svd(A, full_matrices=False); return (U @ V).reshape(k, M, M)
    refs = [rng.normal(size=(M, 2)) for _ in range(2)]; refs = [r / np.linalg.norm(r, axis=1)[:, None] for r in refs]
    ps = [rng.dirichlet(np.ones(M) * 5) for _ in range(2)] if rng.random() < .5 else [np.ones(M) / M] * 2
    S_ = rng.normal(size=(2 * M * 2, 2 * M)); S_ = np.linalg.qr(S_)[0].reshape(-1, 1, 2 * M)   # rank-one tests on slot x reference
    X = [[], []]; r_ = [[], []]; dl = [0, 0]; kap = 1
    for Sm in S_:
        cs = [np.array([Sm[0].reshape(M, 2)[i] @ refs[x][i] for i in range(M)]) for x in (0, 1)]
        for Am in inst(2):
            for Bm in inst(2):
                ga, gb = Am.conj().T @ Am, Bm.conj().T @ Bm
                for x in (0, 1):
                    q = abs(cs[x]) ** 2 * np.diag(ga).real * np.diag(gb).real
                    a = np.sqrt(ps[x]) * cs[x]
                    X[x].append((a.conj() @ (ga * gb) @ a).real); r_[x].append((ps[x] * q).sum())
                    e = 1 - .5 * (abs(np.diag(Am)) ** 2 / np.diag(ga).real + abs(np.diag(Bm)) ** 2 / np.diag(gb).real)
                    dl[x] += (ps[x] * q * e).sum(); w = np.sqrt(ps[x] * q); kap = max(kap, w.max() / w.min())
    G = .5 * abs(np.subtract(*X)).sum()
    Drec = .5 * sum(np.abs(np.linalg.eigvalsh(ps[0][i] * np.outer(refs[0][i], refs[0][i]) - ps[1][i] * np.outer(refs[1][i], refs[1][i]))).sum() for i in range(M))
    assert abs(sum(X[0]) - 1) < 1e-8
    worstgap = min(worstgap, Drec + 2 * (1 + kap) * sum(dl) - G)
print(f"  500 random complete protocols with references: least slack {worstgap:.4f}  [{time.time()-T0:.0f}s]")
assert worstgap > -1e-9
x = 1e-3      # two slots, exact small-error ratio
for pp in (.5, .8, .95):
    k = math.sqrt(pp / (1 - pp)); th = np.linspace(0, math.pi / 2, 20001); a, b = x * np.sin(th), x * np.cos(th)
    co = (a * np.sqrt(1 - b * b) + b * np.sqrt(1 - a * a)) ** 2
    rr = (2 * math.sqrt(pp * (1 - pp)) * co / (pp * a * a + (1 - pp) * b * b)).max()
    print(f"  two slots, kappa={k:.3f}: best ratio {rr:.4f}, 2(kappa+1/kappa)={2*(k+1/k):.4f}, Theorem A {2*(1+k):.4f}")

# ------------------------------------------------------------------ shell construction
print("7. Shells: my own cost table for the three branches (xi=1)")
for L in (8, 64, 512, 8192):
    t = 1 / (4 * L); x2 = 1 / (8 * L); N1 = 64 * L
    y = np.zeros(L); acc = 0.
    for k in range(L): y[k] = 4 * t + .5 * acc; acc += y[k] ** 2
    cum = np.r_[0, np.cumsum(y ** 2)[:-1]]
    drift = np.array([sum(y[j] * 2. ** (j - l) for j in range(max(0, l - 60), l)) for l in range(L)])
    e0 = np.sqrt(x2 / N1) * 2. ** -np.arange(L)
    need = .5 * x2 + .25 * .25 * cum                       # positive same-shell term, times 1/N_l
    swap = need / .25 / 4 * 1.01                           # swap of error e gives coherence 4e with one partner
    d = .5 * e0 + .25 * .5 * drift + .25 * swap            # half the time a shell is a source, target chance 1/2 kept below
    d2 = .5 * e0 + .25 * .5 * .5 * drift + .25 * swap
    lM = math.log2(1 + N1 * (4. ** min(L, 500) - 1) / 3) if L <= 500 else math.log2(N1 / 3) + 2 * L
    print(f"  L={L}: log2M={lM:.0f} G={math.sqrt(1/32):.3f} delta_wc between {d2.max():.6f} and {d.max():.6f}, y_max*L={y.max()*L:.2f}")

# ------------------------------------------------------------------ trees on random pairs
print("8. Explicit message trees on random pairs, M=4, delta=0.05 (lower bound on G)")
def tree(depth, M=4, d=.05, batch=60, iters=1500):
    P = []
    for t in range(depth):         # half the starts are wide random trees, half are noisy tilt-ask-erase trees
        q = torch.randn(batch, 2 ** t, 3) * torch.tensor([1.5, 2., 2.]); h = batch // 2
        if t < depth - 2: base = torch.tensor([0., 2., -2.]) if t == 0 else torch.tensor([0., 3., -1.])
        else: base = torch.tensor([.785, 3., -3.])
        q[:h] = base + .5 * torch.randn(h, 2 ** t, 3)
        if 0 < t < depth - 2: q[:h, 1::2, 1:] = q[:h, 1::2, 1:].flip(-1)   # question follows the last answer
        P.append(q)
    W = [torch.randn(batch, 2 ** depth) * .8 for _ in (0, 1)]      # each holder's last rewrite before the audit
    for p in P + W: p.requires_grad_(True)
    opt = torch.optim.Adam(P + W, lr=.03); I = torch.eye(2)
    def sq(E):
        s = torch.sqrt((E[..., 0, 0] * E[..., 1, 1] - E[..., 0, 1] ** 2).clamp_min(1e-14))
        tr = torch.sqrt(E[..., 0, 0] + E[..., 1, 1] + 2 * s)
        return (E + s[..., None, None] * I) / tr[..., None, None]
    def run():
        E = [torch.eye(2).expand(batch, 1, 2, 2), torch.eye(2).expand(batch, 1, 2, 2)]
        for t in range(depth):
            th = P[t][..., 0]; v = torch.stack([torch.cos(th), torch.sin(th)], -1); u = torch.stack([-torch.sin(th), torch.cos(th)], -1)
            a, b = torch.sigmoid(P[t][..., 1]), torch.sigmoid(P[t][..., 2])
            Q = a[..., None, None] * v[..., :, None] * v[..., None, :] + b[..., None, None] * u[..., :, None] * u[..., None, :]
            h = t % 2; r = sq(E[h]); new = torch.stack([r @ Q @ r, r @ (I - Q) @ r], 2).flatten(1, 2)
            old = E[1 - h].repeat_interleave(2, 1); E = [new, old] if h == 0 else [old, new]
        G = (E[0][..., 0, 1] * E[1][..., 0, 1]).abs().sum(1)
        c = []
        for w, e in zip(W, E):
            r = sq(e); co, si = torch.cos(w), torch.sin(w)
            c.append(torch.stack([co * r[..., 0, 0] - si * r[..., 1, 0], si * r[..., 0, 1] + co * r[..., 1, 1]], -1) ** 2)
        g = [torch.diagonal(e, dim1=-2, dim2=-1) for e in E]
        eq = 1 - .25 * ((c[0] * g[1]).sum((1, 2)) + (c[1] * g[0]).sum((1, 2)))
        ne = 1 - .25 * ((c[0] * g[1].flip(-1)).sum((1, 2)) + (c[1] * g[0].flip(-1)).sum((1, 2)))
        return G, eq, ne
    l1 = l2 = torch.full((batch,), 1.5)
    for i in range(iters):
        G, eq, ne = run(); v1, v2 = eq - d, ne - d * M / 2; mu = 60.
        loss = (-G + (torch.relu(l1 + mu * v1) ** 2 + torch.relu(l2 + mu * v2) ** 2) / (2 * mu)).sum()
        opt.zero_grad(); loss.backward(); opt.step()
        if i % 50 == 49:
            with torch.no_grad(): l1, l2 = torch.relu(l1 + mu * v1), torch.relu(l2 + mu * v2)
    with torch.no_grad():
        G, eq, ne = run(); over = torch.maximum(eq / d, ne / (d * M / 2)).clamp_min(1.)
        Gs = G / over                       # mix with "do nothing" so both limits hold exactly
        j = int(Gs.argmax()); return Gs[j].item(), eq[j].item(), ne[j].item()
for depth in (2, 4, 6):
    g, a, b = tree(depth)
    print(f"  {depth} rounds: G={g:.4f} (equal {a:.4f}, unequal in pair {b:.4f}); Protocol 1 gives 0.2000, random-pair limit {F2(.075):.4f}")
print(f"done in {time.time()-T0:.0f}s")
