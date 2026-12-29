"""Checks for ARROW-AND-SELF.md. numpy only, a few seconds.

A1 two observers whose records point opposite ways in one reversible circuit
A2 the paradox loop, and random two-way coupling
A3 best accuracy of writing a d-valued word into a memory of known spectrum
B  what a self-tester can and cannot hold at once
C  erased-and-rebuilt records against persistent ones
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261228)


# ---------- GF(2) helpers ----------
def rank2(m):
    m = (np.array(m, dtype=np.uint8) & 1).copy()
    r = 0
    for c in range(m.shape[1]):
        p = np.nonzero(m[r:, c])[0]
        if len(p) == 0:
            continue
        p = p[0] + r
        m[[r, p]] = m[[p, r]]
        hit = np.nonzero(m[:, c])[0]
        m[hit[hit != r]] ^= m[r]
        r += 1
        if r == m.shape[0]:
            break
    return r


def nullspace2(m):
    """Columns span {v : m v = 0}."""
    m = (np.array(m, dtype=np.uint8) & 1).copy()
    n, r, piv = m.shape[1], 0, []
    for c in range(n):
        p = np.nonzero(m[r:, c])[0] if r < m.shape[0] else []
        if len(p) == 0:
            continue
        p = p[0] + r
        m[[r, p]] = m[[p, r]]
        hit = np.nonzero(m[:, c])[0]
        m[hit[hit != r]] ^= m[r]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    out = np.zeros((n, len(free)), dtype=np.uint8)
    for j, f in enumerate(free):
        out[f, j] = 1
        for i, c in enumerate(piv):
            out[c, j] = m[i, f]
    return out


def cnots(n, count):
    return [tuple(rng.choice(n, 2, replace=False)) for _ in range(count)]


# ---------- A1 ----------
n, T = 14, 8          # world bits, events (one memory cell per event per observer)
N = n + 2 * T         # layout: world | A | B
A, B = n, n + T
scramble = [cnots(n, 60) for _ in range(T)]


def step(v, k, talk=None):
    """Scramble the world, then copy world bit 0 (event k) into cell k of A and B."""
    for c, t in scramble[k]:
        v[t] ^= v[c]
    if talk is not None:                       # memories act back on the world
        for m, w in talk[k]:
            v[w] ^= v[m]
    e = v[0].copy()
    v[A + k] ^= v[0]
    v[B + k] ^= v[0]
    return e


def unstep(v, k, talk=None):
    v[B + k] ^= v[0]
    v[A + k] ^= v[0]
    if talk is not None:
        for m, w in reversed(talk[k]):
            v[w] ^= v[m]
    for c, t in reversed(scramble[k]):
        v[t] ^= v[c]


def run(v, talk=None):
    states, events = [v.copy()], []
    for k in range(T):
        events.append(step(v, k, talk))
        states.append(v.copy())
    return states, np.array(events)


def solutions(talk=None):
    """Basis of initial states with A blank at the start and B blank at the end."""
    st, _ = run(np.eye(N, dtype=np.uint8), talk)
    cons = np.vstack([st[0][A:A + T], st[-1][B:B + T]])
    return nullspace2(cons), rank2(cons)


print("A1. Opposite records in one reversible circuit")
basis, rk = solutions()
print(f"  constraints {rk} of {N} bits; solution space 2^{basis.shape[1]} of 2^{N}")
assert rk == 2 * T and basis.shape[1] == n
shots = 4000
v = (basis.astype(int) @ rng.integers(0, 2, (basis.shape[1], shots)) % 2).astype(np.uint8)
st, ev = run(v)
back = st[-1].copy()
for k in reversed(range(T)):
    unstep(back, k)
assert np.array_equal(back, st[0])             # exact reversibility
print("  t  A:past A:future  B:past B:future  H(A) H(B) H(all)   (accuracy; bits)")
for t in range(T + 1):
    ma, mb = st[t][A:A + T] == ev, st[t][B:B + T] == ev
    f = lambda m: f"{m.mean():.2f}" if m.size else "  - "
    # entropies: rank of the linear map restricted to the solution space
    s_lin = basis.copy()
    for k in range(t):
        step(s_lin, k)
    HA, HB, H = rank2(s_lin[A:A + T]), rank2(s_lin[B:B + T]), rank2(s_lin)
    print(f"  {t}  {f(ma[:t])}   {f(ma[t:])}      {f(mb[:t])}   {f(mb[t:])}      {HA}    {HB}    {H}")
    assert (t == 0 or ma[:t].all()) and (t == T or mb[t:].all())
    assert (HA, HB, H) == (t, T - t, n)

# 'generality': redraw the world at one end, keep the memories there fixed
for end in ("start", "finish"):
    w = (st[0] if end == "start" else st[-1]).copy()
    w[:n] = rng.integers(0, 2, (n, shots))
    if end == "finish":
        for k in reversed(range(T)):
            unstep(w, k)
    st2, ev2 = run(w)
    a = (st2[-1][A:A + T] == ev2).mean()       # A read after all events
    b = (st2[0][B:B + T] == ev2).mean()        # B read before all events
    print(f"  world redrawn at the {end}: A accuracy {a:.2f}, B accuracy {b:.2f}")

print("A2. Loops")
for flip in (0, 1):
    ok = []
    for b0 in (0, 1):
        w, b = 0, b0                           # world bit fixed at the start
        w ^= b ^ flip                          # B's 'future' record changes the event
        b ^= w                                 # event copied to B
        ok += [b0] if b == 0 else []           # B must end blank
    print(f"  B tells the world {'the opposite of' if flip else 'exactly'} its record: {len(ok)} consistent histories")
dims, erank = [], []
for _ in range(200):
    talk = [[(int(rng.integers(A, N)), int(rng.integers(0, n))) for _ in range(4)] for _ in range(T)]
    bas, _ = solutions(talk)
    s, e = run(bas.copy(), talk)
    dims.append(bas.shape[1])
    erank.append(rank2(e))
    assert np.array_equal(s[-1][A:A + T], e) and np.array_equal(s[0][B:B + T], e)
print(f"  200 random two-way couplings: solution bits min {min(dims)}, free event bits "
      f"min {min(erank)} / mean {np.mean(erank):.2f} of {T}; both observers' records exact in all")


# ---------- A3 ----------
def haar(D):
    q, r = np.linalg.qr(rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)))
    return q * (np.diag(r) / abs(np.diag(r)))


def best(lam, d):
    lam, x = np.sort(lam)[::-1], len(lam) / d
    k = int(np.floor(x + 1e-12))
    return lam[:k].sum() + ((x - k) * lam[k] if k < len(lam) else 0)


def attain(lam, d):
    """Explicit states and readout reaching best(lam, d), any D."""
    lam, D = np.sort(lam)[::-1], len(lam)
    k = D // d
    m, total, povm = D - d * k, 0.0, np.zeros((D, D), complex)
    for x in range(d):
        first = [np.eye(D)[x * k + i].astype(complex) for i in range(k)]
        P = sum((np.outer(u, u.conj()) for u in first), np.zeros((D, D), complex))
        if m:                                  # harmonic frame on the leftover space
            u = np.zeros(D, complex)
            u[d * k:] = np.exp(2j * np.pi * x * np.arange(m) / d) / np.sqrt(m)
            P = P + (m / d) * np.outer(u, u.conj())
            first.append(u)
        q, _ = np.linalg.qr(np.array(first + [np.eye(D)[i] for i in range(D)]).T)
        q[:, :len(first)] = np.array(first).T
        assert np.allclose(q.conj().T @ q, np.eye(D))
        total += np.trace(P @ (q * lam) @ q.conj().T).real / d
        povm += P
    assert np.allclose(povm, np.eye(D))
    return total


print("A3. Best accuracy for a d-valued word, memory spectrum lambda")
for d, D in [(2, 4), (2, 5), (3, 6), (4, 6), (5, 3)]:
    lam = np.sort(rng.dirichlet(np.ones(D)))[::-1]
    line = f"  d={d} D={D}: formula {best(lam, d):.6f}, construction {attain(lam, d):.6f}"
    assert abs(best(lam, d) - attain(lam, d)) < 1e-12
    if d == 2:                                 # Helstrom optimum over random unitaries
        top = 0
        for _ in range(20000):
            u = haar(D)
            g = np.diag(lam) - (u * lam) @ u.conj().T
            top = max(top, .5 + .25 * abs(np.linalg.eigvalsh(g)).sum())
        line += f", best of 20000 random writes {top:.6f}"
        assert top <= best(lam, d) + 1e-12
    print(line)

# ---------- B ----------
print("B. System S, memory M, verdict: pass probability of the joint test on S and M")
phi = np.array([1, 0, 0, 1]) / np.sqrt(2)
P = np.outer(phi, phi)
rho_in = P                                     # M agrees with S, no copy elsewhere
rho_out = np.diag([.5, 0, 0, .5])              # a further copy sits outside S and M
agree = np.diag([1, 0, 0, 1])
for name, r in [("record only inside", rho_in), ("copy outside", rho_out)]:
    after = sum(p @ r @ p for p in (np.diag([1, 0, 0, 0]), np.diag([0, 0, 0, 1])))
    print(f"  {name}: M matches S {np.trace(agree @ r):.2f}, test passes {np.trace(P @ r):.2f}, "
          f"test after M is read out {np.trace(P @ after):.2f}")
r0 = np.diag([1., 0, 0, 0])                    # calibrate with b=0, test, then read M
post = P @ r0 @ P + (np.eye(4) - P) @ r0 @ (np.eye(4) - P)
print(f"  b=0 prepared, test run, M then reads 0 with probability {post[0, 0]:.2f}")

# ---------- C ----------
print("C. Record R and backup B in sum_x |x>|x>/sqrt(d), plus probes")
d = 4
ghz = np.zeros((d, d))
ghz[range(d), range(d)] = 1 / np.sqrt(d)
sub = np.zeros((d, d))
add = np.zeros((d, d))
for x, y in itertools.product(range(d), repeat=2):
    sub[(x - y) % d, y] += ghz[x, y]           # R -> R - B : R is blank
for x, y in itertools.product(range(d), repeat=2):
    add[(x + y) % d, y] += sub[x, y]           # R -> R + B : R rebuilt
print(f"  overlap after erase and rebuild {np.sum(add * ghz):.2f}; "
      f"chance R shows the word mid-way {sum(sub[x, x] ** 2 for x in range(d)):.2f}")
idc = np.outer(ghz.ravel(), ghz.ravel())
deph = np.diag(np.diag(idc))
gap = .5 * abs(np.linalg.eigvalsh(idc - deph)).sum()
print(f"  coherent memory against read-and-rebuilt memory: gap {gap:.4f} with an entangled probe "
      f"(1-1/d = {1 - 1 / d:.4f}), 0 with words alone")
