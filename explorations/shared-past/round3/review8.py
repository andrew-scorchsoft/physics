"""Referee's checks of CLOCK.md. Own code: clock.py was not opened.
Run: OPENBLAS_NUM_THREADS=1 python review8.py   (one process, about a minute)
Parties' functions get only the state and public data, never s, g, h."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools, math, time
import numpy as np
from math import comb

rng = np.random.default_rng(8088)
T0 = time.time()


def head(t):
    print(f"\n== {t}   [{time.time()-T0:.0f} s]")


# ---------- partition of Statement 2 ----------
def arcs_partition(M, w):
    J = (M - w) // (3 * w)
    blocks = [[] for _ in range(3 * w)]
    last = None
    for j in range(J):
        while True:
            o = rng.permutation(3)
            if o[0] != last:
                break
        last = o[2]
        for p in range(3):
            arc = (3 * j + p) * w + rng.permutation(w)
            for c in range(w):
                blocks[o[p] * w + c].append(int(arc[c]))
    return blocks + [[l] for l in range(3 * J * w, M)]


def spacing_ok(blocks, M, w):
    for B in blocks:
        b = sorted(B)
        if len(b) > 1 and min((b[(i+1) % len(b)] - b[i]) % M for i in range(len(b))) < w:
            return False
    return sorted(sum(blocks, [])) == list(range(M))


def balanced(M):
    z = np.array([1] * (M // 2) + [-1] * (M // 2))
    return rng.permutation(z)


# ---------- full simulation on M^3 dimensions ----------
def protocol(psi, M, blocks, r0, w, shape, qs, want):
    """psi[S,Alice,Bob]. Returns dict outcome -> weight.
    want='flag': P(refused). want=(l,b): P(Alice wrong), P(Bob wrong), P(stop)."""
    F = np.exp(-2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / math.sqrt(M)
    L = np.arange(M)
    tot = ref = aw = bw = stop = 0.0
    for q in qs:
        phi = np.tensordot(F[q], psi, axes=(0, 0))             # S reads its Fourier label
        phi = np.exp(2j * np.pi * q * L / M)[:, None] * phi     # Alice's correction
        for B in blocks:
            B = sorted(B); n = len(B)
            sub = phi[B, :]
            if np.abs(sub).max() < 1e-13:
                continue
            v = np.sqrt(shape[B]); v = v / np.linalg.norm(v)
            left = sub.copy()
            for r in range(r0, r0 + w):                         # Bob reads the offset
                cols = [(l + r) % M for l in B]
                s2 = sub[:, cols]
                left[:, cols] = 0
                if np.abs(s2).max() < 1e-13:
                    continue
                for p in range(n):                              # Alice's Fourier label in B
                    a = np.exp(-2j * np.pi * p * np.arange(n) / n) / math.sqrt(n)
                    chi = np.exp(2j * np.pi * p * np.arange(n) / n) * (a @ s2)
                    yes = v * (v @ chi)
                    no = chi - yes
                    tot += (np.abs(yes)**2).sum() + (np.abs(no)**2).sum()
                    ref += (np.abs(no)**2).sum()
                    if want != 'flag':
                        pk = np.abs(yes)**2 + np.abs(no)**2
                        for k in range(n):
                            aw += pk[k] * (B[k] != want[0])
                            bw += pk[k] * (cols[k] != want[1])
            x = (np.abs(left)**2).sum()                         # Bob finds no fitting slot: stop
            tot += x; stop += x
    return tot, ref, aw, bw, stop


def state(M, c, z, s, g, h):
    psi = np.zeros((M, M, M), complex)
    i = np.arange(M)
    psi[(i+s) % M, (i+g) % M, (i+h) % M] = c * z
    return psi


def sim():
    head("1. Full simulation, Statement 2, offsets correlated with S")
    laws = {
        "s=g, h free":        lambda M, w: ((g := int(rng.integers(M))), g, g + 2 + int(rng.integers(w))),
        "s=7g+3h":            lambda M, w: ((lambda g, h: (7*g + 3*h, g, h))((g := int(rng.integers(M))), g + 2 + int(rng.integers(w)))),
        "s decides h-g":      lambda M, w: ((s := int(rng.integers(M))), int(rng.integers(M)), None),
    }
    for M, w in ((34, 3), (40, 2), (46, 5)):
        J = (M - w) // (3*w); R = M - 3*J*w
        bl = arcs_partition(M, w); assert spacing_ok(bl, M, w)
        n = np.array([len(b) for b in bl])
        dform = (2 * (n - 1) / n).sum() / M
        z = balanced(M); c = np.ones(M) / math.sqrt(M); flat = np.ones(M) / M
        worst = 0
        for name, law in laws.items():
            for _ in range(2):
                s, g, h = law(M, w)
                if h is None:
                    h = g + 2 + s % w
                qs = list(range(M)) if M == 34 else list(rng.choice(M, 6, replace=False))
                f = len(qs) / M
                t0, r0_, *_ = protocol(state(M, c, 1, s, g, h), M, bl, 2, w, flat, qs, 'flag')
                t1, r1_, *_ = protocol(state(M, c, z, s, g, h), M, bl, 2, w, flat, qs, 'flag')
                pred = 1 - sum(len(B) * np.mean([z[(l-g) % M] for l in B])**2 for B in bl) / M
                worst = max(worst, abs(t0/f - 1), abs(t1/f - 1), abs(r0_), abs(r1_/f - pred))
        # named runs, each slot, one draw of offsets
        s, g, h = 5, 11, 11 + 2 + w - 1
        ea = eb = 0; mx = 0
        for i in range(M):
            e = np.zeros(M); e[i] = 1
            t, _, a, b, _ = protocol(state(M, e, 1, s, g, h), M, bl, 2, w, flat, [3], ((i+g) % M, (i+h) % M))
            ea += a * M / M; eb += b * M / M; mx = max(mx, a * M)
        print(f" M={M} w={w} J={J} R={R}: largest mismatch with formulas {worst:.1e}; "
              f"errors {ea:.4f} {eb:.4f}, formula {dform:.4f}, 6f={6*w/M:.4f}; worst slot {mx:.4f}")
        # audit runs where the rows name different slots
        A = N = S = 0
        for _ in range(60):
            i, k = rng.choice(M, 2, replace=False)
            psi = np.zeros((M, M, M), complex); psi[(i+s) % M, (i+g) % M, (k+h) % M] = 1
            t, _, a, b, st = protocol(psi, M, bl, 2, w, flat, [3], ((i+g) % M, (k+h) % M))
            A += a * M; S += st * M; N += 1
        print(f"    rows naming different slots: Alice's row wrong {A/N:.2f}, noticed and stopped {S/N:.2f}")


# ---------- exact average over the random partition ----------
def exact_loss(z, M, w):
    J = (M - w) // (3*w)
    S = z[:3*J*w].reshape(3*J, w).sum(1) / w
    f = S.reshape(J, 3)
    T = np.array([[.5, .25, .25], [.5, .25, .25], [0, .5, .5]])
    ex2 = (f**2).sum() / 3
    carry = np.zeros(3)
    for j in range(J):                       # carry_k = sum over earlier j of E[f_j ; place k now]
        if j:
            carry = (carry + f[j-1] / 3) @ T
        ex2 += 2 * carry @ f[j]
    one = (1 - S**2).sum() / 3
    return 3 * w * (one + ex2) / (J * M) + (M - 3*J*w) / M


def adversary():
    head("2. Statement 2 averaged over partitions: adversarial signs")
    M, w = 58, 4; z = balanced(M)
    mc = np.mean([sum(sum(z[l] for l in B)**2 / len(B) for B in arcs_partition(M, w)) / M for _ in range(8000)])
    print(f" formula {exact_loss(z, M, w):.4f} against sampling {mc:.4f}")
    for M, w in ((100, 5), (130, 4), (252, 7), (500, 5), (1000, 10)):
        J = (M - w) // (3*w); f = w / M
        best = 0
        for start in range(6):
            m = M // w
            arcs = [np.sign(np.sin(2*np.pi*(np.arange(M) + .5)*k/M + start)) for k in (1, m//6, m//4, m//3, m//2)]
            z = arcs[start % 5].astype(int) if start < 5 else balanced(M)
            z[z == 0] = 1
            while z.sum() != 0:
                i = rng.choice(np.where(z == np.sign(z.sum()))[0]); z[i] *= -1
            cur = exact_loss(z, M, w)
            for _ in range(2500):
                size = rng.choice([1, 2, w])
                a, b = rng.integers(M, size=2)
                ia, ib = (a + np.arange(size)) % M, (b + np.arange(size)) % M
                y = z.copy(); y[ia], y[ib] = z[ib].copy(), z[ia].copy()
                if y.sum() != 0: continue
                v = exact_loss(y, M, w)
                if v >= cur: z, cur = y, v
            best = max(best, cur)
        d = 3*w*J/M * 2*(J-1)/J**2
        print(f" M={M} w={w}: worst (1-G)/f found {best/f:.2f}, bound {(14+16/(3*J)):.2f}; delta/f {d/f:.2f}; "
              f"lock at that delta {4*d*(1-d) if d<.5 else 1:.3f}, G {1-best:.3f}")


def fixed_partition():
    head("3. A FIXED public partition met by a sign or offset chosen afterwards")
    M, w = 120, 5
    bl = arcs_partition(M, w)
    order = rng.permutation(len(bl)); z = np.zeros(M, int); tot = 0
    for i in sorted(order, key=lambda i: -len(bl[i])):
        sg = -1 if tot > 0 else 1
        z[bl[i]] = sg; tot += sg * len(bl[i])
    loss = lambda z, g, bl: sum(sum(z[(l-g) % M] for l in B)**2 / len(B) for B in bl) / M
    print(f" sum of sign {z.sum()}, G at offset 0 = {1-loss(z,0,bl):.3f}; with a fresh partition "
          f"{1-np.mean([loss(z,0,arcs_partition(M,w)) for _ in range(300)]):.3f}")
    out = []
    for _ in range(40):
        z = balanced(M); bl = arcs_partition(M, w)
        l = [loss(z, g, bl) for g in range(M)]; out.append((np.mean(l), max(l)))
    print(f" random signs, fixed partition: mean loss {np.mean([o[0] for o in out])*M/w:.2f}f, worst offset up to {max(o[1] for o in out)*M/w:.2f}f")


# ---------- Statement 5 ----------
def slow_partition(y, M, W, w):
    """y = sign in Alice's slots at the first offset of the window."""
    V = max(W, w) - 1
    starts = [l for l in range(M) if y[l] != y[l-1]]
    d = np.zeros(M, int)
    for l in range(M):
        d[l] = min((l - s) % M for s in starts)
    bl = [[l for l in range(M) if d[l] == k] for k in range(V)]
    pl = [l for l in range(M) if d[l] >= V and y[l] > 0]
    mi = [l for l in range(M) if d[l] >= V and y[l] < 0]
    assert len(pl) == len(mi)
    P = len(pl)
    if P < w:                                    # referee's addition: the extra condition isn't needed
        return bl + [[a, b] for a, b in zip(pl, mi)], P
    t = P // w; lens = [P // t + (j < P % t) for j in range(t)]
    col = [c for n in lens for c in range(n)]
    ex = [[] for _ in range(max(lens))]
    for lst in (pl, mi):
        for l, c in zip(lst, col): ex[c].append(l)
    return bl + ex, P


def slow():
    head("4. Statement 5: slow signs")
    cnt = [0, 0]; bad = 0; tight = 0
    def test(runs, W, w, turn):
        nonlocal bad, tight
        y = np.array(sum(([(-1)**i] * r for i, r in enumerate(runs)), [])); M = len(y); y = np.roll(y, turn)
        bl, P = slow_partition(y, M, W, w); V = max(W, w) - 1
        ok = spacing_ok(bl, M, w) and all(sum(y[(l-g) % M] for l in B) == 0 for B in bl for g in range(W))
        delta = sum(2*(len(B)-1)/len(B) for B in bl) / M
        ok &= delta <= (2*V + 4*w + 2) / M + 1e-12
        tight = max(tight, delta * M / (2*V + 4*w + 2))
        cnt[P >= w] += 1; bad += not ok
    # every slow sign at small M
    for M in (12, 16, 20, 24):
        for W, w in itertools.product(range(1, 6), repeat=2):
            lo = max(W, w)
            def comps(rest, k):
                if k == 1:
                    if rest >= lo: yield (rest,)
                    return
                for a in range(lo, rest - lo*(k-1) + 1):
                    for c in comps(rest - a, k-1): yield (a,) + c
            for k in range(1, M // (2*lo) + 1):
                if lo == 1 and M > 12: continue
                if lo == 2 and M > 16: continue
                for a in comps(M//2, k):
                    for b in comps(M//2, k):
                        test([x for p in zip(a, b) for x in p], W, w, 0)
    for _ in range(300):
        W, w = rng.integers(1, 12, size=2); lo = max(W, w); k = int(rng.integers(1, 6))
        a = lo + rng.multinomial(20, np.ones(k)/k); b = lo + rng.multinomial(20, np.ones(k)/k)
        test([int(x) for p in zip(a, b) for x in p], int(W), int(w), int(rng.integers(50)))
    print(f" signs tested {sum(cnt)} ({cnt[0]} with fewer than w left-over slots of a sign, outside the statement); "
          f"failures {bad}; largest delta/bound {tight:.2f}")
    # a FAST sign that is certain too
    M, c = 60, 5; z = np.array([(-1)**i for i in range(M)]); bl = [list(range(a, M, c)) for a in range(c)]
    print(f" alternating sign, run length 1, M=60, w=5, blocks modulo 5: spacing {spacing_ok(bl,M,5)}, balanced at all 60 offsets "
          f"{all(sum(z[(l-g)%M] for l in B)==0 for B in bl for g in range(M))}, delta {sum(2*(len(B)-1)/len(B) for B in bl)/M:.3f}")


def noblock():
    head("5. Exact balance")
    z = np.array([1 if c == '+' else -1 for c in "+-+-+---++-+--++"]); M = 16
    def exists(z, w, W, M):
        for n in range(2, M // w + 1, 2):
            for B in itertools.combinations(range(M), n):
                if all((B[(i+1) % n] - B[i]) % M >= w for i in range(n)) and \
                   all(z[(np.array(B) - g) % M].sum() == 0 for g in range(W)): return True
        return False
    print(" quoted sign, w=3, window 6: any balanced block?", exists(z, 3, 6, M), "| window 3:", exists(z, 3, 3, M))
    def logcount(M, w):
        tot = 0.0
        for n in range(2, M // w + 1, 2):
            N = M * comb(M - n*(w-1) - 1, n-1) // n
            tot += math.exp(min(700, math.log(N) + w * (math.log(comb(n, n//2)) - n*math.log(2))))
        return tot
    out = []
    for M in (16, 24, 36, 48, 64, 256, 1024, 4096, 16384):
        w = next(w for w in range(2, M) if logcount(M, w) < 1); out.append(f"{M}:{w} ({w/math.sqrt(M):.2f} sqrt M)")
    print(" expected number of exact blocks below 1 from w =", ", ".join(out))
    out = []
    for f in (.02, .05, .1):
        M = next(M for M in range(100, 400000, 20) if (1 + 1/f) * math.log2(M+1) < f*M); out.append(f"f={f}: M>{M}")
    print(" the proved bound (M+1)^(1+M/w)2^-w drops below 1 only for", ", ".join(out))


def constants():
    head("6. Where the bounds say anything")
    def J(f): return math.floor((1-f)/(3*f) + 1e-12)
    grid = np.arange(1, 2500) / 1e4
    ok = lambda F: max([f for f in grid if F(f)], default=None)
    lock = lambda d: 4*d*(1-d) if d < .5 else 1
    G = lambda f: 1 - 14*f - 16*f/(3*J(f)) if f <= .25 else -1
    print(f" Statement 2: bound on G positive up to f = {ok(lambda f: G(f) > 0):.4f}; beats 4d(1-d) at d=6f up to f = {ok(lambda f: G(f) > lock(6*f)):.4f}")
    print(f"   with equal independent windows (h-g has 2w_1-1 values) that is each keeper within {ok(lambda f: G(f) > lock(6*f))/2:.4f} of the packet")
    print(f" DATED: G=1 beats the lock whenever 2.343(f+1/M)<1/2, f < {0.5/2.3431:.3f} for large M, so on its whole range f<=1/8")
    print(f" Statement 4 (origin known): positive up to theta = {ok(lambda t: 1-28*t > 0):.4f}, beats the lock up to {ok(lambda t: 1-28*t > lock(12*t)):.4f} (it allows 0.05)")
    # floor, in CLOCK's f
    for M, w1 in ((10000, 101), (10000, 501)):
        fl = max((1 - 2*(L-1)/w1) / (math.ceil(M/L) + 2) for L in range(1, w1))
        print(f" floor for two independent windows of {w1} in {M}: {fl:.5f} = {fl*M/w1:.3f} w_1/M = {fl*M/(2*w1-1):.3f} f")
    for C in (0, 1, 4.5, 14):
        f = .005; u = np.linspace(.001, .499, 999)
        d = 0
        for x in np.linspace(0, .01, 4001):     # smallest delta obeying the box with 1-G = C f, one window f
            if min((max(0, 1-2*a-2*x)**.5 - (x/(a*f))**.5) for a in u[::20]) <= 0 or \
               max((max(0, 1-2*a-2*x)**.5 - (x/(a*f))**.5) for a in u[::5]) <= math.sqrt(C*f):
                if max((max(0, 1-2*a-2*x)**.5 - (x/(a*f))**.5) for a in u[::5]) <= math.sqrt(C*f):
                    d = x; break
        print(f"   box at f=0.005 with 1-G = {C}f needs delta >= {d/f:.3f} f")


# ---------- not flat ----------
def bell(M, sig):
    x = np.arange(M) - M // 2; p = np.exp(-x**2 / (2*sig**2)); return p / p.sum()


def shaped():
    head("7. Statement 4 and the bell packet")
    # full simulation
    M, w, sig = 44, 2, 8.5
    p = bell(M, sig); c = np.sqrt(p)
    z = np.array([1 if x < M//2 else -1 for x in range(M)]); z[M//2] = 0
    z = np.where(np.arange(M) % 2 == 0, 1., -1.)
    z = z.copy(); bal = (p*z).sum()
    bl = arcs_partition(M, w); worst = 0; g0 = 6
    for (s, g, r) in ((3, 6, 1), (17, 9, 2), (40, 4, 1)):
        Q = p[(np.arange(M) - g0) % M]; Pp = p[(np.arange(M) - g) % M]
        for sg in (np.ones(M), z):
            t, ref, *_ = protocol(state(M, c, sg, s, g, g + r), M, bl, 1, w, Q, [1, 9, 30], 'flag')
            zz = sg[(np.arange(M) - g) % M]
            pred = 1 - sum((zz[B]*np.sqrt(Pp[B]*Q[B])).sum()**2 / Q[B].sum() for B in map(np.array, bl))
            worst = max(worst, abs(t*M/3 - 1), abs(ref*M/3 - pred))
    print(f" full simulation M=44, w=2, s moving with g: mismatch {worst:.1e} (sign out of balance by {bal:.1e})")
    # averaged losses against the bound; per-slot error
    for M, w, sig in ((400, 1, 12.), (700, 2, 33.), (900, 3, 60.)):
        p = bell(M, sig); th = w * p.max(); L = np.arange(M)
        res = []; slot = np.zeros(M); minq = 9
        for name in ("flip", "wave w", "wave 3w", "random"):
            for sh in (0, int(.3*sig)):
                if name == "flip":
                    z = np.where(L < M//2, 1., -1.); z[M//2] = 0
                elif name == "random":
                    h = rng.choice([-1., 1.], M//2 - 1); z = np.zeros(M); z[M//2+1:] = h; z[1:M//2] = -h[::-1]
                else:
                    k = w if name == "wave w" else 3*w; z = np.where(((L - M//2) // k) % 2 == 0, 1., -1.)
                    a = z.copy(); a[1:M//2] = -z[M//2+1:][::-1]; a[M//2] = 0; a[0] = 0; z = a
                g0 = int(rng.integers(M)); Q = p[(L-g0) % M]; P = p[(L-g0-sh) % M]; D = np.sqrt(P*Q); zz = z[(L-g0-sh) % M]
                eta2 = D.sum()**2; lo = 0; dd = 0
                for _ in range(60):
                    for B in map(np.array, arcs_partition(M, w)):
                        q = Q[B].sum(); t2 = Q[B]/q
                        lo += (D[B].sum()**2 * -1 + (zz[B]*D[B]).sum()**2) / q
                        if len(B) > 1:
                            minq = min(minq, q*6*w); e = 2*t2*(1-t2); dd += (P[B]*e).sum()
                            if sh == 0: slot[(B-g0) % M] = np.maximum(slot[(B-g0) % M], e)
                lo = 1 + lo/60; dd /= 60
                res.append((lo/(28*th + 5*(1-eta2)), dd/(12*th), lo, dd, name, sh))
        a = max(res); b = max(res, key=lambda r: r[1])
        print(f" M={M} w={w} sigma={sig:.0f} theta={th:.3f}: worst (1-G)/bound {a[0]:.2f} ({a[4]}, shift {a[5]}), delta/bound {b[1]:.2f}, "
              f"least q_B*6w {minq:.2f}; largest slot error: peak {slot[abs(L-M//2)<sig/2].max():.3f}, beyond 2 sigma {slot[abs(L-M//2)>2*sig].max():.3f}, 12 theta {12*th:.2f}")


def destroy():
    head("9. No records kept: all three read Fourier labels, any offsets at all")
    M = 24; L = np.arange(M); F = np.exp(-2j*np.pi*np.outer(L, L)/M)/math.sqrt(M); worst = 0
    for _ in range(20):
        z = balanced(M); s, g, h = rng.integers(M, size=3)
        for sg, want in ((np.ones(M), 1.0), (z, 0.0)):
            A = np.einsum('i,qi,pi,ti->qpt', sg/math.sqrt(M), F[:, (L+s) % M], F[:, (L+g) % M], F[:, (L+h) % M])
            P = np.abs(A)**2; tot = L[:, None, None] + L[None, :, None] + L[None, None, :]
            worst = max(worst, abs(P[tot % M == 0].sum() - want), abs(P.sum() - 1))
    print(f" labels sum to 0 mod M: always without the sign, never with it; largest departure {worst:.1e}. So G=1 with no clock")


def joint():
    head("8. Joint test on a bell packet, sigma=24 (loss = 1 - trace distance)")
    sig = 24; M = 420; x = np.arange(M) - M/2 + .5; c = np.exp(-x**2/(4*sig**2)); c /= np.linalg.norm(c)
    for name, z in (("one flip", np.sign(x)), ("run 2 sigma", np.where(np.floor(x/48) % 2 == 0, 1, -1)), ("run sigma", np.where(np.floor(x/24) % 2 == 0, 1, -1))):
        row = []
        for W in (7, 25, 49):
            r0 = r1 = 0
            for g in range(-(W//2), W//2 + 1):
                a, b = np.roll(c, g), np.roll(c*z, g); r0 = r0 + np.outer(a, a)/W; r1 = r1 + np.outer(b, b)/W
            row.append(1 - np.abs(np.linalg.eigvalsh(r0-r1)).sum()/2)
        N = 4096; pf = lambda v: np.abs(np.fft.fft(v, N))**2/N
        row.append(1 - np.abs(pf(c)-pf(c*z)).sum()/2)
        print(f" {name}: balance {abs((c*c*z).sum()):.0e}, W/sigma about 0.3, 1, 2, unknown:", " ".join(f"{r:.4f}" for r in row))


if __name__ == "__main__":
    sim(); adversary(); fixed_partition(); slow(); noblock(); constants(); shaped(); joint(); destroy()
    print(f"\ntotal {time.time()-T0:.0f} s")
