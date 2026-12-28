"""Noisy simulation of the laboratory test in EXPERIMENT.md. Usage: python experiment.py  (about a minute, NumPy + SciPy)

n record qubits, an n-qubit cat state, one layer of weak gates exp(-i th X_rec Z_cat). No hardware is contacted and no
measured data are used. Two independent simulators:
  fast()  Monte Carlo. Under Pauli noise the state is always two branches (the cat string and its complement), each times
          a product of record qubits, so every shot is exact and cheap at any n.
  dm()    exact density matrix with Kraus channels, checked against fast() at n = 3 with ten times the noise.
Time line: cat made | records made | slot 0 | pulse | slot 1 | slot 2 | read record and cat. A slot is idle or a reading."""
import numpy as np
from scipy.stats import beta
rng = np.random.default_rng(20261228)
P2, P1, SPAM, MEM, XT = 7.9e-4 * 5/4, 2.5e-5 * 3/2, 4.8e-4, 5e-4 * 3/2, 4.8e-5 * 3/2  # infidelity -> Pauli probability
SLOTS = 3

def fan(n):
    out, have = [], 1
    while have < n: out.append([(i, have + i) for i in range(min(have, n - have))]); have *= 2
    return out

def verdict_angle(n, th):                      # cat phase direction that best separates watched and unwatched, fixed ahead
    return np.angle(np.exp(2j * n * th) - np.cos(2 * th)**n)

def fast(n, th, kind, reads=(), hidden=None, sealed=False, N=400000, noise=1., pulses=1, m=None, zflip=0., phi=None, idle=True):
    """kind C: |+>^n, M: |+>^n with secret random phase flips, B: random basis words. reads: slots with a real reader.
    hidden: list of slots, one drawn per shot. m: only the first m couplings act. Returns a dictionary of mean values."""
    p2, p1, f, mem, xt = [noise * v for v in (P2, P1, SPAM, MEM, XT)]
    phi = verdict_angle(n, th) if phi is None else phi
    s = np.zeros((N, 2, n), np.int8); s[:, 1, 0] = 1; c = np.full((N, 2), 2**-.5, complex)
    a = np.zeros((N, 2, n, 2), np.complex64)
    def cz(i, on):  c[on] *= 1 - 2 * s[on][:, :, i]
    def cpauli(i, k):                          # k = 0,1,2,3 for I,X,Y,Z on cat qubit i (global phases dropped)
        z = k >= 2; cz(i, z); x = (k == 1) | (k == 2); s[x, :, i] ^= 1
    def rpauli(j, k):
        z = k >= 2; a[z, :, j, 1] *= -1; x = (k == 1) | (k == 2); a[x, :, j] = a[x, :, j][..., ::-1]
    def one(p): return np.where(rng.random(N) < p, rng.integers(1, 4, N), 0)
    def two(p): k = np.where(rng.random(N) < p, rng.integers(1, 16, N), 0); return k // 4, k % 4
    def layer(p, rec=True):
        for i in range(n):
            cpauli(i, one(p))
            if rec: rpauli(i, one(p))
    def project(j):                            # projective Z reading of record qubit j; branches never interfere here
        pr = (np.abs(c)**2)[:, :, None] * np.abs(a[:, :, j])**2; p1_ = pr[:, :, 1].sum(1) / pr.sum((1, 2))
        z = (rng.random(N) < p1_).astype(np.int8); amp = np.take_along_axis(a[:, :, j], z[:, None, None].astype(int), 2)[:, :, 0]
        c[:] = c * amp; c[:] /= np.sqrt((np.abs(c)**2).sum(1))[:, None]; a[:, :, j] = 0; a[np.arange(N), :, j, z] = 1
        return z
    def read(on):                              # measure and re-prepare what was reported, only where on is true
        nonlocal a, c
        keep = a.copy(), c.copy(); rep = np.zeros((N, n), np.int8)
        for j in range(n):
            rep[:, j] = project(j) ^ (rng.random(N) < f); w = rep[:, j] ^ (rng.random(N) < f)
            a[:, :, j] = 0; a[np.arange(N), :, j, w] = 1
        a[~on] = keep[0][~on]; c[~on] = keep[1][~on]
        for i in range(n): cpauli(i, np.where(on, one(n * xt), 0))   # stray light from n readings on each cat qubit
        return rep
    cpauli(0, one(p1))
    for i in range(n): s[rng.random(N) < f, :, i] ^= 1
    for L in fan(n):
        for i, t in L:
            s[:, :, t] ^= s[:, :, i]; k, l = two(p2); cpauli(i, k); cpauli(t, l)
        layer(mem, rec=False)
    x = rng.integers(0, 2, (N, n)).astype(np.int8)
    if kind == 'B': a[np.arange(N)[:, None], :, np.arange(n)[None], x] = 1
    else:
        a[:] = 2**-.5
        if kind == 'M': a[..., 1] *= (1 - 2 * x)[:, None, :]
    for j in range(n):                         # preparation error: flips a word, or the sign of |+>
        g = rng.random(N) < f; rpauli(j, np.where(g, 1 if kind == 'B' else 3, 0)); rpauli(j, one(p1))
        if zflip: rpauli(j, np.where(rng.random(N) < zflip, 3, 0))
    out = {}; first = None; ever = np.zeros(N, bool); good = np.ones(N, bool); seal = None
    h = rng.choice(hidden, N) if hidden else np.full(N, -1)
    def slot(q):
        nonlocal first, ever, good, seal
        if sealed and q == 0:
            seal = np.zeros((N, n), np.int8)
            for j in range(n):
                z = project(j); k, l = two(p2); rpauli(j, k); seal[:, j] = z ^ ((l == 1) | (l == 2)) ^ (rng.random(N) < f)
                for _ in range(2 + pulses): u = one(mem); seal[:, j] ^= (u == 1) | (u == 2)
        on = (h == q) | (q in reads)
        if on.any():
            r = read(on); good &= ~on | (r == x).all(1)
            if q in reads:
                if first is None: first = r
                ever |= (r != first).any(1)
        layer(mem)
    slot(0); q = 1; t = th / pulses; co, si = np.cos(t), np.sin(t)
    for _ in range(pulses):
        for j in range(n if m is None else m):
            z = 1 - 2 * s[:, :, j]; r = a[:, :, j]; a[:, :, j] = co * r - 1j * si * z[..., None] * r[..., ::-1]
            k, l = two(p2); rpauli(j, k); cpauli(j, l)
        layer(mem); slot(q); q += 1
    if pulses == 1: slot(q)
    fin = np.stack([project(j) for j in range(n)], 1) ^ (rng.random((N, n)) < f)
    if first is not None: ever |= (fin != first).any(1)
    cpauli(0, one(p1)); w = np.conj(c[:, 0]) * c[:, 1]; w = np.where(s[:, 0, 0] == 1, np.conj(w), w)
    par = 2 * np.real(w * np.exp(-1j * phi)) * (1 - 2 * f)**n
    out['pass'] = ((1 + par) / 2).mean(); out['final_err'] = (fin != x).any(1).mean()
    out['joint_err'] = 1 - (good & (fin == x).all(1)).mean(); out['Q'] = ever.mean()
    if seal is not None: out['seal_err'] = (seal != x).any(1).mean()
    return out

# ---------------------------------------------------------------- exact density matrix, written separately
PAU = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
def dm(n, th, kind, read_slots=(), track=None, noise=10., sealed=False):
    """Returns pass probability, or with track=(word) the probability that every report and the final word equal it
    (kind B prepares that word; kind C sums nothing, so the caller sums over words to get Q)."""
    p2, p1, f, mem, xt = [noise * v for v in (P2, P1, SPAM, MEM, XT)]; V = 2 * n + (n if sealed else 0); D = 2**V
    st = {'r': None}
    def ap(r, G, qs):
        k = len(qs); T = r.reshape((2,) * 2 * V)
        T = np.moveaxis(np.tensordot(G.reshape((2,) * 2 * k), T, (range(k, 2 * k), qs)), range(k), qs)
        qq = [V + q for q in qs]
        T = np.moveaxis(np.tensordot(G.conj().reshape((2,) * 2 * k), T, (range(k, 2 * k), qq)), range(k), qq)
        return T.reshape(D, D)
    def pauli1(r, q, p, ks=(1, 2, 3)): return (1 - p) * r + p / len(ks) * sum(ap(r, PAU[k], [q]) for k in ks)
    def pauli2(r, q, p): return (1 - p) * r + p / 15 * sum(ap(r, np.kron(PAU[i], PAU[j]), q) for i in range(4) for j in range(4) if i + j)
    def read(r, want):
        for j in range(n):
            new = 0
            for z in (0, 1):
                g = ap(r, np.diag([1 - z, z]), [j])
                for b in (0, 1):               # reported z^b, re-prepared with flip u
                    if want is not None and z ^ b != want[j]: continue
                    for u in (0, 1):
                        new = new + (f if b else 1 - f) * (f if u else 1 - f) * ap(g, PAU[b ^ u], [j])
            r = new
        for i in range(n): r = pauli1(r, n + i, n * xt)
        return r
    r = np.zeros((D, D), complex); r[0, 0] = 1; H = (PAU[1] + PAU[3]) / 2**.5
    CX = np.kron(np.diag([1, 0]), PAU[0]) + np.kron(np.diag([0, 1]), PAU[1])
    r = pauli1(ap(r, H, [n]), n, p1)
    for i in range(n): r = pauli1(r, n + i, f, (1,))
    for L in fan(n):
        for i, t in L: r = pauli2(ap(r, CX, [n + i, n + t]), [n + i, n + t], p2)
        for i in range(n): r = pauli1(r, n + i, mem)
    for j in range(n):
        if kind == 'B':
            if track[j]: r = ap(r, PAU[1], [j])
            r = pauli1(r, j, f, (1,))
        else:
            r = pauli1(ap(r, H, [j]), j, f, (3,))
            if kind == 'M': r = pauli1(r, j, .5, (3,))
        r = pauli1(r, j, p1)
    def slot(r, q):
        if sealed and q == 0:
            for j in range(n): r = pauli2(ap(r, CX, [j, 2 * n + j]), [j, 2 * n + j], p2)
        if q in read_slots: r = read(r, track)
        for i in range(2 * n): r = pauli1(r, i, mem)
        return r
    r = slot(r, 0); G = np.cos(th) * np.eye(4) - 1j * np.sin(th) * np.kron(PAU[1], PAU[3])
    for j in range(n): r = pauli2(ap(r, G, [j, n + j]), [j, n + j], p2)
    for i in range(2 * n): r = pauli1(r, i, mem)
    r = slot(slot(r, 1), 2)
    if track is not None:
        for j in range(n): r = (1 - f) * ap(r, np.diag([1 - track[j], track[j]]), [j]) + f * ap(r, np.diag([track[j], 1 - track[j]]), [j])
        return np.trace(r).real
    r = pauli1(r, n, p1); ph = verdict_angle(n, th); M = np.eye(1)
    for q in range(V): M = np.kron(M, PAU[0] if not n <= q < 2 * n else (np.cos(ph) * PAU[1] + np.sin(ph) * PAU[2] if q == n else PAU[1]))
    return (1 + (1 - 2 * f)**n * np.trace(M @ r).real) / 2

def crosscheck():
    n, th, N = 3, np.pi / 12, 1000000; words = [tuple(int(b) for b in f"{x:03b}") for x in range(8)]; worst = 0
    print("Cross-check, n=3, ten times the noise: exact density matrix | fast Monte Carlo (sd about 0.0005)")
    def show(name, a, b):
        nonlocal worst; worst = max(worst, abs(a - b)); print(f"  {name:34s} {a:.5f} | {b:.5f}")
    for name, k, rd in (("unread, coherent", 'C', ()), ("unread, mixture", 'M', ()), ("read before, coherent", 'C', (0,)), ("read after, coherent", 'C', (1,)), ("read every slot, coherent", 'C', (0, 1, 2))):
        show(name + ", pass", dm(n, th, k, rd), fast(n, th, k, rd, N=N, noise=10)['pass'])
    show("sealed, coherent, pass", dm(n, th, 'C', sealed=True), fast(n, th, 'C', sealed=True, N=N, noise=10)['pass'])
    show("word error, unread", 1 - np.mean([dm(n, th, 'B', (), w) for w in words]), fast(n, th, 'B', N=N, noise=10)['final_err'])
    show("Q, watched, coherent", 1 - sum(dm(n, th, 'C', (0, 1, 2), w) for w in words), fast(n, th, 'C', (0, 1, 2), N=N, noise=10)['Q'])
    assert worst < .003, worst

def cp(k, N, al): return (beta.ppf(al / 2, k, N - k + 1) if k else 0., beta.ppf(1 - al / 2, k + 1, N - k) if k < N else 1.)
def S(d, e): c = (d - 2) / (d - 1); r = np.minimum(e, 1 - 1/d); return (c * r + np.sqrt((c * r)**2 + 4 * r * (1 - r))) / 2
def Wlow(D, Q): return np.maximum(D - Q / 2, 0)**2 / Q

if __name__ == "__main__":
    crosscheck(); n = 8; th = np.pi / (4 * n); K = 24; SH = 4000; al = .01 / K; DEL = .04
    ph = verdict_angle(n, th); e0 = 1 - np.cos(th)**(2 * n); D0 = abs(np.exp(2j * n * th) - np.cos(2 * th)**n) / 2
    print(f"\nChosen design n={n}, theta=pi/{4*n}, verdict angle {np.degrees(ph):.2f} deg. Ideal gap = D = {D0:.4f}, e = Q = {e0:.4f}, W>= {Wlow(D0, e0):.2f} (true 8)")
    arms = dict(unread={}, before=dict(reads=(0,)), after=dict(reads=(1,)), random_after=dict(hidden=[1, 2]), hidden_any=dict(hidden=[0, 1, 2]), watched=dict(reads=(0, 1, 2)), sealed=dict(sealed=True))
    R = {}
    for noise in (0., 1., 3.):
        print(f"\nnoise x{noise:g}   pass C  pass M  gap     word err(final) joint err  Q      sealed err")
        for name, kw in arms.items():
            c, m_, b = (fast(n, th, k, noise=noise, **kw) for k in 'CMB'); R[noise, name] = c, m_, b
            print(f"  {name:13s} {c['pass']:.4f}  {m_['pass']:.4f}  {c['pass']-m_['pass']:+.4f}  {b['final_err']:.4f}         {b['joint_err']:.4f}    {c['Q']:.4f}  {b.get('seal_err', float('nan')):.4f}")
        D = R[noise, 'unread'][0]['pass'] - R[noise, 'watched'][0]['pass']; Q = R[noise, 'watched'][0]['Q']
        print(f"  D (fixed verdict) = {D:.4f}, Q = {Q:.4f}, sqrt(8Q)+Q/2 = {(8*Q)**.5+Q/2:.4f}, W >= {Wlow(D, Q):.2f}")
        u, w = (fast(n, th, 'B', reads=r, pulses=4, noise=noise) for r in ((), (0, 1, 2, 3, 4)))
        uC, wC = (fast(n, th, 'C', reads=r, pulses=4, noise=noise) for r in ((), (0, 1, 2, 3, 4))); R[noise, 'zeno'] = u, w
        print(f"  pulse in 4 parts: final word error unwatched {u['final_err']:.4f}, watched {w['final_err']:.4f}; D {uC['pass']-wC['pass']:.4f}, Q {wC['Q']:.4f}, W >= {Wlow(uC['pass']-wC['pass'], wC['Q']):.2f} (true 32)")
    h = np.sqrt(np.log(2 * K / .01) / (2 * SH)); print(f"\n{SH} shots per setting, {K} means, 99% simultaneous: Hoeffding +-{h:.4f}")
    p = {a: [x['pass'] for x in R[1., a]] for a in arms}; Q = R[1., 'watched'][0]['Q']; e = R[1., 'unread'][2]['final_err']; se = R[1., 'sealed'][2]['seal_err']
    MC = 4000; b = lambda q: rng.binomial(SH, q, MC) / SH
    lo = lambda x: beta.ppf(al / 2, x * SH, SH - x * SH + 1); hi = lambda x: beta.ppf(1 - al / 2, x * SH + 1, SH - x * SH)
    G = lo(b(p['unread'][0])) - hi(b(p['unread'][1])); eh = hi(b(e)); D = lo(b(p['unread'][0])) - hi(b(p['watched'][0])); Qh = hi(b(Q))
    W1 = Wlow(D, Qh); W2 = Wlow(D - DEL, Qh + DEL); q5 = lambda v: f"median {np.median(v):.3f}, 1st pct {np.quantile(v, .01):.3f}, 99th {np.quantile(v, .99):.3f}"
    print("  lower gap, unread arm:", q5(G)); print("  sealed ceiling S_256 at upper word error:", q5(S(256, eh)))
    G2 = lo(b(p['random_after'][0])) - hi(b(p['random_after'][1])); print("  lower gap, reader at random time after pulse:", q5(G2)); print("  sealed ceiling at its joint error:", q5(S(256, hi(b(R[1., 'random_after'][2]['joint_err'])))))
    print("  upper Q:", q5(Qh)); print("  lower D:", q5(D)); print("  W bound, perfect watcher assumed:", q5(W1)); print(f"  W bound, {DEL} allowed for watcher damage in D and in Q:", q5(W2))
    zu, zw = R[1., 'zeno'][0]['final_err'], R[1., 'zeno'][1]['final_err']; print("  Zeno, lower end of (unwatched - watched) word error:", q5(lo(b(zu)) - hi(b(zw))))
    s5 = lambda a, b_: int(np.ceil(25 * (a * (1 - a) + b_ * (1 - b_)) / (a - b_)**2)); print(f"  shots per setting for 5 standard errors: gap {s5(p['unread'][0], p['unread'][1])}, D {s5(p['unread'][0], p['watched'][0])}, Zeno {s5(zu, zw)}")
    print("\nFaults at today's noise (gap unread | gap read-before | word error | D | Q | W bound)")
    for name, kw in (("over-rotated 10%", dict(th=1.1)), ("under-rotated 10%", dict(th=.9)), ("only 2 couplings, same signal", dict(m=2, th=4.)), ("only 4 couplings, same signal", dict(m=4, th=2.)), ("record phase flips 5% each", dict(zflip=.05)), ("record phase flips 20% each", dict(zflip=.2)), ("record phase flips 50% each", dict(zflip=.5))):
        t = th * kw.pop('th', 1); phm = ph if 'm' not in kw else np.angle(np.exp(2j * kw['m'] * t) - np.cos(2 * t)**kw['m']); kw['phi'] = phm
        c, m_, bb, bf, wt = fast(n, t, 'C', **kw), fast(n, t, 'M', **kw), fast(n, t, 'B', **kw), fast(n, t, 'C', reads=(0,), **kw), fast(n, t, 'C', reads=(0, 1, 2), **kw)
        bm = fast(n, t, 'M', reads=(0,), **kw); D = c['pass'] - wt['pass']
        print(f"  {name:30s} {c['pass']-m_['pass']:+.4f} | {bf['pass']-bm['pass']:+.4f} | {bb['final_err']:.4f} | {D:.4f} | {wt['Q']:.4f} | {Wlow(D, wt['Q']):.2f}")
    print("\nScaling at theta=pi/4n (ideal gap, e | noisy gap, word error, Q)")
    for nn in (4, 8, 16, 32, 48):
        t = np.pi / (4 * nn); N = 100000 if nn < 32 else 30000; c, m_, bb = (fast(nn, t, k, N=N) for k in 'CMB'); w = fast(nn, t, 'C', reads=(0, 1, 2), N=N)
        print(f"  n={nn:2d}  {abs(np.exp(2j*nn*t)-np.cos(2*t)**nn)/2:.4f} {1-np.cos(t)**(2*nn):.4f} | {c['pass']-m_['pass']:.4f} {bb['final_err']:.4f} {w['Q']:.4f}")
