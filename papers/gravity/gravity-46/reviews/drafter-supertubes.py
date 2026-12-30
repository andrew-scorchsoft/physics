"""Drafter's test of the case e=(0,1) in Theorem 3 of Gravity 46: fluxed D6s plus one two-charge supertube, 5D flat asymptotics.
If the matrix is positive, S11 = Z2 V must be positive at the supertube (condition N) and I4 > |omega|^2 everywhere.
Run:  python3 -B drafter-supertubes.py [seed]     about a minute."""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from check import form, matrix, omega, fields
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 5); ip = lambda u, v: u@form@v


def sample():
    n = rng.integers(1, 4); q = rng.choice([-1, 1, 2], n); q[-1] = 1-q[:-1].sum()
    if q[-1] == 0: return None
    X = rng.normal(size=(n+1, 3)); l = np.exp(rng.normal(size=3)); P = rng.normal(size=(n, 2))*2
    w = [q[a]*np.array([1, -P[a, 1], -P[a, 0], P[a].prod()]) for a in range(n)]; h1 = np.array([0, 0, 0, -l[2]])
    r = np.linalg.norm(X[:, None]-X[None], axis=2)+np.eye(n+1)
    y = h1+sum(w[b]/r[n, b] for b in range(n))                    # H_a^1 at the supertube; Denef there says (ws, y) = 0
    B = np.linalg.svd((form@y)[None])[2][1:]; ev, U = np.linalg.eigh(B@form@B.T); c = np.zeros(3)
    for sgn in (1, -1):                                           # a random null vector at right angles to y
        k = np.where(sgn*ev > 0)[0]
        if len(k) == 0: return None
        a = rng.normal(size=len(k)); c[k] = a/np.linalg.norm(a)/np.sqrt(abs(ev[k]))
    ws = (U@c)@B*np.exp(rng.normal())*rng.choice([-1, 1])
    A = np.zeros((n, n+1)); rhs = np.zeros(n); h2 = np.array([0, -l[0], -l[1], 0]); D = np.array([0, 0, 0, 1.])
    for a in range(n):                                            # the other equations are linear in the P2_a and the constant c
        A[a, a] += ip(w[a], h1+sum(w[b]/r[a, b] for b in range(n) if b != a)); A[a, n] = ip(w[a], D)
        rhs[a] = -(ip(w[a], h2)+ip(w[a], ws)/r[a, n])
        for b in range(n):
            if b != a: A[a, b] -= ip(w[a], w[b])/r[a, b]
    s = np.linalg.lstsq(A, rhs, rcond=None)[0]
    return [np.outer(w[a], [1, -s[a]]) for a in range(n)]+[np.outer(ws, [0, 1])], np.stack([h1, h2+s[n]*D], 1), X, ip(y, y)


count = {}; skipped = 0; t0 = time.time()
while time.time()-t0 < 60:
    s = sample()
    if s is None: continue
    G, h, X, yy = s; M, bad = matrix(G, h, X)
    e = np.linalg.eigvalsh(M); e = np.delete(e, np.argsort(abs(e))[:len(G)])
    if bad > 1e-8 or abs(e.min()) < 1e-9*abs(e).max(): skipped += 1; continue
    ok = True
    for N, lo, hi in ((3000, -4, 3), (100000, -8, 7)):            # look again, much wider, if nothing bad was seen
        if not ok or (N > 3000 and e.min() > 0): break
        d = rng.normal(size=(N, 3)); d /= np.linalg.norm(d, axis=1)[:, None]; p = X[rng.integers(len(X), size=N)]+d*10**rng.uniform(lo, hi, N)[:, None]
        _, S, I4 = fields(G, h, X, p); keep = np.abs(S[:, 0, 0]*S[:, 1, 1])*1e-11 < np.abs(I4)
        ok = not ((I4 <= (omega(G, X, p)**2).sum(1)) & keep).any() and (S[:, 0, 0] > 0).all()
    k = (bool(e.min() > 0), bool(ok), bool(yy > 0)); count[k] = count.get(k, 0)+1
print("matrix positive | causal where sampled | S11 > 0 at the supertube")
for k in sorted(count, reverse=True): print("  %-13s | %-20s | %-5s  %d" % (*k, count[k]))
print("skipped (rounding):", skipped)
