"""Independent test of FREEZE3.md (P61). Written from DATED.md and REVIEW5.md section A5 only.

Imports nothing from this folder; review5.py was not opened.
Run:  OPENBLAS_NUM_THREADS=1 python3 holdout3.py [1|2|3|4|signs|small|all]
States are kept as lists of (S slot, Alice label, Bob label, amplitude).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools, sys, time
from collections import Counter
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

SEED = 20261229
C = 2 - np.sqrt(2)


def err(n):
    """One-keeper error for a perfect test on n slots."""
    return 1 - (1 - C / n) ** 2


def promise(M, w):
    return 2 * C * (2 * w + 2) / M


def floor_bound(M, w):
    return max((1 - 2 * (L - 1) / w) / (-(-M // L) + 2) for L in range(1, w // 2 + 2))


# ---------------------------------------------------------------- partitions
def valid(blocks, z, w):
    M = len(z)
    if sorted(s for b in blocks for s in b) != list(range(M)):
        return False
    for b in blocks:
        if len(b) < 2 or sum(z[s] for s in b) != 0:
            return False
        for p, q in itertools.combinations(b, 2):
            d = (p - q) % M
            if min(d, M - d) < w:
                return False
    return True


def colour_half(arcs, z, K, rng):
    """Step 2: spread each sign evenly over K colours, each at most once per arc."""
    left = [{1: [s for s in a if z[s] == 1], -1: [s for s in a if z[s] == -1]} for a in arcs]
    out = []
    for k in range(K, 0, -1):
        P, N = (sum(len(a[t]) for a in left) for t in (1, -1))
        need = [j for j, a in enumerate(left) if len(a[1]) + len(a[-1]) == k]
        opt = [j for j, a in enumerate(left) if 0 < len(a[1]) + len(a[-1]) < k]
        assert all(len(a[1]) + len(a[-1]) <= k for a in left)
        pick = None
        for p, n in rng.permutation([(p, n) for p in {P // k, -(-P // k)} for n in {N // k, -(-N // k)}]):
            mixed = [j for j in need if left[j][1] and left[j][-1]]
            onlyp = [j for j in need if left[j][1] and not left[j][-1]]
            onlym = [j for j in need if left[j][-1] and not left[j][1]]
            op = [j for j in opt if not left[j][-1]]
            om = [j for j in opt if not left[j][1]]
            ob = [j for j in opt if left[j][1] and left[j][-1]]
            for u in rng.permutation(len(mixed) + 1):
                dp, dm = p - len(onlyp) - u, n - len(onlym) - (len(mixed) - u)
                if dp < 0 or dm < 0:
                    continue
                fp, fm = max(0, dp - len(op)), max(0, dm - len(om))
                if fp + fm > len(ob):
                    continue
                for lst in (mixed, op, om, ob):
                    rng.shuffle(lst)
                pick = {j: 1 for j in onlyp + mixed[:u] + op[:dp - fp] + ob[:fp]}
                pick.update({j: -1 for j in onlym + mixed[u:] + om[:dm - fm] + ob[fp:fp + fm]})
                break
            if pick is not None:
                break
        assert pick is not None, "step 2 fails"
        out.append({j: left[j][t].pop() for j, t in pick.items()})
    assert not any(a[1] or a[-1] for a in left)
    return out


def proof_partition(z, w, rng, paths=None, which=0):
    """Follow steps 1 to 5. `which` picks one of the balanced cut positions."""
    M = len(z); L = w
    assert M % (4 * L) == 0 and M >= 8 * L and sum(z) == 0
    A = M // L
    cuts = [j * L for j in range(A)]
    seen = []
    for sweep in range(L):
        for j in range(A):
            arcs = [[(cuts[a] + r) % M for r in range((cuts[(a + 1) % A] - cuts[a]) % M)] for a in range(A)]
            if sum(z[s] for a in arcs[::2] for s in a) == 0:
                seen.append(arcs)
            cuts[j] += 1
    assert seen, "step 1 fails"
    arcs = seen[which % len(seen)]
    blocks = []
    for half in (arcs[::2], arcs[1::2]):
        size = Counter(map(len, half))
        K = max(size)
        assert size == {L: A // 2} or (size[L + 1] == size[L - 1] == 1), "step 1 sizes"
        cols = colour_half(half, z, K, rng)
        s = [sum(z[v] for v in c.values()) for c in cols]
        assert set(s) <= {-1, 0, 1}
        plus, minus = [i for i, v in enumerate(s) if v == 1], [i for i, v in enumerate(s) if v == -1]
        assert len(plus) == len(minus) and (K > L or not plus)
        extra = 0
        for ia, ib in zip(plus, minus):
            a, b = cols[ia], cols[ib]
            assert len(a) == len(b) and len(a) % 2 == 1
            la, lb = [j for j in a if j not in b], [j for j in b if j not in a]
            mv = [j for j in la if z[a[j]] == 1]; mw = [j for j in lb if z[b[j]] == -1]
            if mv:
                b[mv[0]] = a.pop(mv[0]); tag = "move"
            elif mw:
                a[mw[0]] = b.pop(mw[0]); tag = "move"
            elif la or lb:
                j = next(j for j in a if j in b and z[a[j]] == 1 and z[b[j]] == -1)
                a[j], b[j] = b[j], a[j]
                b[la[0]] = a.pop(la[0]); tag = "swap"
            else:
                assert all(len(half[j]) == L - 1 for j in range(len(half)) if j not in a)
                p, q = next((p, q) for p in a for q in b if p != q and z[a[p]] == 1 and z[b[q]] == -1)
                blocks.append([a.pop(p), b.pop(q)]); extra += 1; tag = "extra"
            if paths is not None:
                paths[tag] += 1
        assert extra <= 1
        blocks += [list(c.values()) for c in cols]
    blocks = [sorted(int(v) for v in b) for b in blocks]
    assert valid(blocks, z, w) and len(blocks) <= 2 * w + 2, "partition fails"
    return blocks, len(seen)


def milp_partition(z, w, K, limit=60, small=0):
    """Independent search: K balanced blocks, spacing w. None if infeasible, 'time' if undecided.

    small = number of blocks forced to have exactly two slots."""
    M = len(z); nv = M * K
    rows, lo, hi = [], [], []
    def add(idx, val, a, b):
        r = np.zeros(nv); r[idx] = val; rows.append(r); lo.append(a); hi.append(b)
    for s in range(M):
        add([s * K + c for c in range(K)], 1, 1, 1)
    for c in range(K):
        for s in range(M):
            add([((s + r) % M) * K + c for r in range(w)], 1, 0, 1)
        add([s * K + c for s in range(M)], z, 0, 0)
        add([s * K + c for s in range(M)], 1, 2, 2 if c < small else M)
    ub = np.ones(nv)
    if not small:
        for c in range(1, K):
            ub[c] = 0
    r = milp(np.zeros(nv), constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.ones(nv),
             bounds=Bounds(0, ub), options={"time_limit": limit})
    if r.status == 2:
        return None
    if r.x is None:
        return "time"
    x = r.x.reshape(M, K).round().astype(int)
    b = [[s for s in range(M) if x[s, c]] for c in range(K)]
    assert valid(b, z, w)
    return b


def fewest(z, w, limit=60):
    undecided = False
    for K in range(w, 2 * w + 3):
        b = milp_partition(z, w, K, limit)
        if isinstance(b, list):
            return K, b, not undecided
        undecided |= b == "time"
    return None, None, not undecided


def avg_err(blocks):
    return sum(len(b) * err(len(b)) for b in blocks) / sum(map(len, blocks))


# ---------------------------------------------------------------- the instrument
class Protocol:
    """S: P_B then <phi_s|.  Alice: P_g then <phi_a|, later writes k+g.
    Bob: P_h, phase correction, K_guess = R/sqrt2 + |chi_guess><chi_guess|, reads k.
    If a label falls outside the believed range, all stop, rows stay put, guess 0."""

    def __init__(self, z, w, blocks, wa, wb):
        self.z, self.w, self.blocks, self.wa, self.wb = np.array(z), w, blocks, wa, wb
        self.M = len(z)
        self.F, self.K = [], []
        for B in blocks:
            n = len(B); j = np.arange(n)
            self.F.append(np.exp(-2j * np.pi * np.outer(j, j) / n) / np.sqrt(n))   # rows are bras
            chi = [np.ones(n) / np.sqrt(n), self.z[B] / np.sqrt(n)]
            R = np.eye(n) - sum(np.outer(c, c) for c in chi)
            self.K.append([R / np.sqrt(2) + np.outer(c, c) for c in chi])
        self.maps = {}
        for side, w0 in (("A", wa), ("B", wb)):
            for m, B in enumerate(blocks):
                d = {(i + w0 + r) % self.M: (r, p) for p, i in enumerate(B) for r in range(w)}
                assert len(d) == len(B) * w, "ranges overlap"
                self.maps[side, m] = d

    def completeness(self):
        """Every node of the message tree sums to the identity on the full M-dimensional space."""
        M, w = self.M, self.w; bad = 0.0
        E = np.zeros((M, M), complex)
        for m, B in enumerate(self.blocks):
            n = len(B)
            V = np.zeros((n, M), complex); V[:, B] = self.F[m]
            E += V.conj().T @ V
            for side, w0 in (("A", self.wa), ("B", self.wb)):
                rest = np.eye(M)
                for r in range(w):
                    pos = [(i + w0 + r) % M for i in B]; rest[pos, pos] = 0
                assert set(np.unique(np.diag(rest))) <= {0.0, 1.0}
                for t in range(n if side == "B" else 1):       # Bob's settings: s+a mod n
                    T = rest.astype(complex)
                    for r in range(w):
                        pos = [(i + w0 + r) % M for i in B]
                        if side == "A":
                            U = np.zeros((n, M), complex); U[:, pos] = self.F[m]
                            T += U.conj().T @ U
                        else:
                            D = np.diag(np.exp(2j * np.pi * t * np.arange(n) / n))
                            for g in (0, 1):
                                U = np.zeros((n, M), complex); U[:, pos] = self.K[m][g] @ D
                                T += U.conj().T @ U
                    bad = max(bad, abs(T - np.eye(M)).max())
        return max(bad, abs(E - np.eye(M)).max())

    def run(self, terms):
        """terms: (S slot, Alice label, Bob label, amplitude). Yields (prob, guess, Alice label, Bob label).

        Labels are None for 'left untouched'."""
        out = []
        for m, B in enumerate(self.blocks):
            n = len(B); pos = {i: p for p, i in enumerate(B)}
            mA, mB = self.maps["A", m], self.maps["B", m]
            groups = {}
            for i, a, b, c in terms:
                if i in pos:
                    ra, pa = mA.get(a, (None, a)); rb, pb = mB.get(b, (None, b))
                    groups.setdefault((ra, rb), []).append((pos[i], pa, pb, c))
            for (ra, rb), g in groups.items():
                if ra is None or rb is None:
                    # rows are untouched, S reads its slot: distinct (i,a,b) are orthogonal
                    out.append((sum(abs(t[3]) ** 2 for t in g), 0, None, None))
                    continue
                F = self.F[m]
                # amp[s, a, Bob position]
                amp = np.zeros((n, n, n), complex)
                for ps, pa, pb, c in g:
                    amp[:, :, pb] += c * np.outer(F[:, ps], F[:, pa])
                s = np.arange(n)
                ph = np.exp(2j * np.pi * np.add.outer(s, s)[:, :, None] * s[None, None, :] / n)
                amp = amp * ph
                for guess in (0, 1):
                    pr = (abs(amp @ self.K[m][guess].T) ** 2).sum((0, 1))
                    for k in range(n):
                        out.append((pr[k], guess, (B[k] + self.wa + ra) % self.M, (B[k] + self.wb + rb) % self.M))
        return out

    def gap(self, g, h):
        M = self.M; p = []; tot = []
        for x in (0, 1):
            o = self.run([(i, (i + g) % M, (i + h) % M, (self.z[i] if x else 1) / np.sqrt(M)) for i in range(M)])
            p.append(sum(q for q, gs, *_ in o if gs == 1)); tot.append(sum(q for q, *_ in o))
        assert np.allclose(tot, 1)
        return p[1] - p[0]

    def errors(self, i, a, b):
        """Definite S slot i, Alice label a, Bob label b: chance each row no longer reads its own label."""
        o = self.run([(i, a, b, 1.0)])
        assert abs(sum(q for q, *_ in o) - 1) < 1e-9
        return np.array([sum(q for q, _, x, _ in o if x is not None and x != a),
                         sum(q for q, _, _, y in o if y is not None and y != b)])

    def score(self, ga, hb, law):
        """ga, hb: offsets (absolute). Returns G, per-slot errors averaged over the law, and per-pair extremes."""
        M = self.M; G = 0; E = np.zeros((M, 2)); Gs = []; Es = []
        for u, g in enumerate(ga):
            for v, h in enumerate(hb):
                x = self.gap(g, h)
                e = np.array([self.errors(i, (i + g) % M, (i + h) % M) for i in range(M)])
                G += law[u, v] * x; E += law[u, v] * e; Gs.append(x); Es.append(e.mean(0))
        return G, E, np.array(Gs), np.array(Es)


# ---------------------------------------------------------------- signs
def rand_sign(M, rng):
    return [int(v) for v in rng.permutation([1] * (M // 2) + [-1] * (M // 2))]


def balance(z, rng):
    z = list(z)
    while sum(z):
        t = 1 if sum(z) > 0 else -1
        z[rng.choice([i for i, v in enumerate(z) if v == t])] = -t
    return z


def named_signs(M, rng):
    d = {"alternating": [1, -1] * (M // 2), "two halves": [1] * (M // 2) + [-1] * (M // 2)}
    for r in (2, 3, 4, 5, 6, 7, 8, 11):
        d[f"runs of {r}"] = balance([1 if (i // r) % 2 == 0 else -1 for i in range(M)], rng)
    for p in (3, 5, 7, 9, 11, 13):
        for t in range(3):
            base = rng.choice([1, -1], p)
            d[f"near period {p}, {t}"] = balance([int(base[i % p]) for i in range(M)], rng)
    for a in (2, 6, 12, 18):   # a run, an alternating stretch, the opposite run
        d[f"mixed {a}"] = [1] * a + [1, -1] * (M // 2 - a) + [-1] * a
        d[f"split {a}"] = [1] * a + [-1] * (M // 2) + [1] * (M // 2 - a)
        d[f"halves of ++- and --+, {a}"] = balance([[1, 1, -1][i % 3] * (1 if i < M // 2 else -1) * (-1 if i < a else 1)
                                                   for i in range(M)], rng)
    return d


# ---------------------------------------------------------------- items
def items12(which):
    M, w = 48, {1: 3, 2: 6}[which]
    rng = np.random.default_rng(SEED)
    z = rand_sign(M, rng)
    law = rng.random((w, w)); law /= law.sum()
    wa, wb = (int(v) for v in rng.integers(M, size=2))
    print(f"\nITEM {which}: M={M} w={w} windows start at {wa}, {wb}; promise {promise(M, w):.4f}")
    print("  sign", "".join("+" if v > 0 else "-" for v in z))
    proof, _ = proof_partition(z, w, np.random.default_rng(1))
    K, best, sure = fewest(z, w, 120)
    for name, blocks in (("proof's partition", proof), (f"fewest blocks found ({K}, minimum shown: {sure})", best)):
        P = Protocol(z, w, blocks, wa, wb)
        G, E, Gs, Es = P.score([wa + r for r in range(w)], [wb + r for r in range(w)], law)
        d = E.mean(0)
        print(f"  {name}: {len(blocks)} blocks, sizes {sorted(map(len, blocks))}")
        print(f"    completeness {P.completeness():.1e}; 1-G = {1 - G:.1e}, worst pair {1 - Gs.min():.1e}")
        print(f"    average error Alice {d[0]:.6f} Bob {d[1]:.6f}; formula {avg_err(blocks):.6f}; spread over offset pairs {np.ptp(Es):.1e}")
        print(f"    worst slot {E.max():.4f}; slots at one half: {(E[:, 0] > 0.4999).sum()}; lock formula at this error {4 * d.max() * (1 - d.max()):.4f}")
        for m, B in enumerate(blocks):
            assert np.allclose(E[B], err(len(B)))
        ok = 1 - G < 1e-9 and d.max() <= promise(M, w)
        print("    PASS" if ok else "    FAIL")
        if blocks is proof:
            r2 = np.random.default_rng(5); t = []
            for _ in range(300):
                i, j, k = (int(v) for v in r2.integers(M, size=3)); g, h = wa + r2.integers(w), wb + r2.integers(w)
                t.append(np.r_[P.errors(i, (j + g) % M, (k + h) % M), P.errors(i, (i + g) % M, (k + h) % M)])
            t = np.mean(t, 0)
            print(f"    not claimed: rows naming three independent slots, errors {t[0]:.2f} {t[1]:.2f}; only Bob's differs, {t[2]:.2f} {t[3]:.2f}")
    print(f"  floor for independent flat windows {floor_bound(M, w):.4f} (= {floor_bound(M, w) * M / w:.3f} f)")


def signs():
    print("\nSIGNS at M=48: proof partition (every balanced cut position) and independent search")
    M = 48
    for w in (3, 6):
        rng = np.random.default_rng(SEED + w); paths = Counter(); most = Counter(); half = 0
        D = named_signs(M, rng)
        pool = list(D.items()) + [("random", rand_sign(M, rng)) for _ in range(1500)]
        for name, z in pool:
            n = 1; q = 0
            while q < n:
                b, n = proof_partition(z, w, rng, paths, q); q += 1
                most[len(b)] += 1
                half = max(half, sum(2 for x in b if len(x) == 2))
        print(f"  w={w}: {len(pool)} signs, blocks used {dict(sorted(most.items()))}, limit {2 * w + 2}; repair steps {dict(paths)}; most slots in blocks of two: {half}")
        res = Counter(); worst = []
        for name, z in (list(D.items()) + pool[-25:] if w == 3 else list(D.items())[:6] + pool[-4:]):
            K, b, sure = fewest(z, w, 20 if w == 3 else 8); res[K, sure] += 1; worst.append((K, name, z))
        print("    fewest blocks by search (number, shown minimal):", dict(res))
        worst.sort(key=lambda t: -t[0]); print("    hardest:", worst[0][0], worst[0][1])
        if w == 3:       # climb: try to raise the fewest number of blocks
            top = 0; t0 = time.time(); tries = 0
            while time.time() - t0 < 150:
                z = list(worst[tries % 8][2]) if tries % 2 else rand_sign(M, rng)
                cur = fewest(z, w, 10)[0]
                for _ in range(12):
                    y = list(z); a = rng.choice([i for i in range(M) if y[i] > 0]); b = rng.choice([i for i in range(M) if y[i] < 0])
                    y[a], y[b] = -1, 1
                    k = fewest(y, w, 10)[0]
                    if k is None or k >= cur:
                        z, cur = y, k or 99
                    if time.time() - t0 > 150: break
                top = max(top, cur); tries += 1
            print(f"    hill climb from {tries} starts: largest 'fewest blocks' seen {top}, limit 8")


def small():
    print("\nEXHAUSTIVE small cases (up to flips; M=24 up to rotations; every balanced cut position for M<=16)")
    for M, w in ((8, 1), (16, 1), (16, 2), (24, 1), (24, 3)):
        rng = np.random.default_rng(3); full = (1 << M) - 1; cnt = 0; paths = Counter(); most = Counter()
        if M <= 16:
            reps = [sum(1 << i for i in c) for c in itertools.combinations(range(M), M // 2) if 0 in c]
        else:                       # necklaces by the standard recursion
            reps = []
            a = [0] * (M + 1)
            def gen(t, p, ones):
                if ones > M // 2 or ones + M - t + 1 < M // 2: return
                if t > M:
                    if M % p == 0 and ones == M // 2: reps.append(sum(a[i + 1] << i for i in range(M)))
                    return
                a[t] = a[t - p]; gen(t + 1, p, ones + a[t])
                if a[t - p] == 0:
                    a[t] = 1; gen(t + 1, t, ones + 1)
            gen(1, 1, 0)
        for v in reps:
            z = [1 if v >> i & 1 else -1 for i in range(M)]
            n, q = 1, 0
            while q < (n if M <= 16 else 1):
                b, n = proof_partition(z, w, rng, paths, q); q += 1; most[len(b)] += 1
            cnt += 1
        print(f"  M={M} w={w}: {cnt} signs, blocks {dict(sorted(most.items()))}, limit {2 * w + 2}, repairs {dict(paths)}", flush=True)
    # whole instrument as one list of dense product operators, no tree shortcut
    M, w = 8, 1; z = [1, 1, -1, 1, -1, -1, 1, -1]
    bl, _ = proof_partition(z, w, np.random.default_rng(2)); P = Protocol(z, w, bl, 3, 6)
    T = np.zeros((M ** 3,) * 2, complex)
    for m, B in enumerate(bl):
        n = len(B); I = np.eye(M)
        pa, pb = [(i + 3) % M for i in B], [(i + 6) % M for i in B]
        qa, qb = [i for i in range(M) if i not in pa], [i for i in range(M) if i not in pb]
        S = np.zeros((M, M)); S[B, B] = 1
        PA, PB = np.diag(np.isin(range(M), pa) * 1.0), np.diag(np.isin(range(M), pb) * 1.0)
        T += np.kron(S, np.eye(M * M) - np.kron(PA, PB))
        for s in range(n):
            for a in range(n):
                fs, fa = np.zeros(M, complex), np.zeros(M, complex); fs[B] = P.F[m][s]; fa[pa] = P.F[m][a]
                for g in (0, 1):
                    U = np.zeros((n, M), complex); U[:, pb] = P.K[m][g] @ np.diag(np.exp(2j * np.pi * (s + a) * np.arange(n) / n))
                    for k in range(n):
                        v = np.kron(np.kron(fs, fa), U[k]); T += np.outer(v.conj(), v)
    print(f"  M=8 w=1: product operators sum to the identity on all 512 dimensions within {abs(T - np.eye(M ** 3)).max():.1e}")


def item3():
    print("\nITEM 3: w=2, least average error found")
    w = 2; Ms = (32, 64, 128); tab = {}
    def best(z):
        K, b, sure = fewest(z, w, 60); e = avg_err(b)
        for t in range(1, K):                      # same number of blocks, some as small as possible
            c = milp_partition(z, w, K, 20, small=t)
            if isinstance(c, list): e, b = min((e, b), (avg_err(c), c), key=lambda q: q[0])
        return K, e, b, sure
    for M in Ms:
        rng = np.random.default_rng(SEED)
        fam = {"seed": rand_sign(M, rng), "alternating": [1, -1] * (M // 2), "two halves": [1] * (M // 2) + [-1] * (M // 2),
               "++--": [1, 1, -1, -1] * (M // 4), "++++----": ([1] * 4 + [-1] * 4) * (M // 8), "+++-+---": [1, 1, 1, -1, 1, -1, -1, -1] * (M // 8)}
        for t in range(12): fam[f"random {t}"] = rand_sign(M, rng)
        for name, z in fam.items():
            tab[M, name] = best(z)
        k, e, b, _ = tab[M, "seed"]
        P = Protocol(fam["seed"], w, b, 5, 17)
        G, E, Gs, _ = P.score([5, 6], [17, 18], np.full((2, 2), .25))
        print(f"  M={M}: seed sign simulated, 1-G={1 - G:.1e}, errors {E.mean(0)}, table {e:.6f}, completeness {P.completeness():.0e}", flush=True)
    names = [n for (M, n) in tab if M == 32]
    for n in names:
        es = [tab[M, n][1] for M in Ms]
        print(f"  {n:12s} blocks {[tab[M, n][0] for M in Ms]} minimal {all(tab[M, n][3] for M in Ms)} errors", " ".join(f"{e:.5f}" for e in es),
              "ratios %.3f %.3f" % (es[0] / es[1], es[1] / es[2]))
    for lab, f in (("hardest sign tried", max), ("easiest sign tried", min)):
        es = [f(tab[M, n][1] for n in names) for M in Ms]
        print(f"  {lab}: errors", " ".join(f"{e:.5f}" for e in es), "ratios %.3f %.3f" % (es[0] / es[1], es[1] / es[2]))
    print("  promise:", " ".join(f"{promise(M, w):.4f}" for M in Ms), " floor:", " ".join(f"{floor_bound(M, w):.4f}" for M in Ms))


def item4():
    M, w = 48, 3
    print(f"\nITEM 4: keepers believe {w} slots, truth is {2 * w}; promise {promise(M, w):.4f}")
    rng = np.random.default_rng(SEED); z = rand_sign(M, rng); rng.random((3, 3)); wa, wb = (int(v) for v in rng.integers(M, size=2))
    r2 = np.random.default_rng(44)
    todo = [("item 1's sign", z), ("alternating", [1, -1] * 24), ("two halves", [1] * 24 + [-1] * 24)] + [(f"random {t}", rand_sign(M, r2)) for t in range(3)]
    for name, y in todo:
        blocks, _ = proof_partition(y, w, np.random.default_rng(1))
        P = Protocol(y, w, blocks, wa, wb)
        for place, off in (("same start", 0), ("centred", -1)):
            law = r2.random((6, 6)); law /= law.sum()
            G, E, Gs, Es = P.score([wa + off + r for r in range(6)], [wb + off + r for r in range(6)], law)
            d = E.mean(0)
            print(f"  {name:14s} {place:10s} G={G:.4f} (pairs {Gs.min():+.3f} to {Gs.max():.3f}) errors {d[0]:.4f} {d[1]:.4f}  loss shown: {G < 1 - 1e-9 or d.max() > promise(M, w)}")


def floors():
    c = [(floor_bound(M, w) * M / w, M, w) for w in list(range(1, 40)) + [64, 128, 256] for M in range(8 * w, 200 * w, 4 * w)]
    print("\nFLOOR over M>=8w: least constant in units of f", min(c), " upper over lower, largest", max(promise(M, w) * M / w / k for k, M, w in c))


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "all"
    for key, fn in (("1", lambda: items12(1)), ("2", lambda: items12(2)), ("signs", signs), ("small", small), ("3", item3), ("4", item4), ("floors", floors)):
        if arg in (key, "all"):
            t = time.time(); fn(); print(f"  [{time.time() - t:.0f} s]", flush=True)
