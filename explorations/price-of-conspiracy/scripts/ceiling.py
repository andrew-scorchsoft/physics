"""Theorem K, checked against the original winning rule with our own arithmetic (field_square.F), not referee 3's code.
L = K[t]/(t^2+t+d). Alice uses w -> Tr(c u^-r w), Bob uses u -> Tr(c^r w^r u), plus the absorbed linear terms."""
import numpy as np
from field_square import F
def run(k):
    f = F(k); q, M = f.q, f.M; r = 1 << (k//2); mul = lambda a, b: int(M[a, b]); rt = f.rt
    d = next(d for d in range(1, q) if all(mul(x, x) ^ x ^ d for x in range(q)))            # t^2+t+d irreducible, norm(a+bt) = a^2+ab+d b^2
    Lm = lambda a, b: (mul(a[0], b[0]) ^ mul(d, mul(a[1], b[1])), mul(a[0], b[1]) ^ mul(a[1], b[0]) ^ mul(a[1], b[1]))
    def pw(a, e):
        o = (1, 0)
        while e: o = Lm(o, a) if e & 1 else o; a = Lm(a, a); e >>= 1
        return o
    tr = lambda a: a[1]                                                                     # trace of a+bt is b, as t + t^q = 1
    norm = lambda a: mul(a[0], a[0]) ^ mul(a[0], a[1]) ^ mul(d, mul(a[1], a[1]))
    U = []
    for p in f.pts: s = int(f.inv[rt[norm(p)]]); U.append((mul(s, p[0]), mul(s, p[1])))
    assert all(norm(u) == 1 for u in U)
    sd = int(rt[d]); ell = lambda u: u[0] ^ mul(sd, u[1])                                   # sqrt(u1u2) = 1 + ell(u)
    E = ((1, 0), (0, 1)); best = 0; rng = np.random.default_rng(1)
    cs = [(a, b) for a in range(q) for b in range(q)][1:]
    if len(cs) > 40: cs = [cs[i] for i in rng.choice(len(cs), 40, replace=False)]
    for c in cs:
        A = []; B = []; cr = pw(c, r)
        for u in U:
            z = Lm(c, pw(u, (q+1)*r-r)); lu = ell(u); A.append(tuple(tr(Lm(z, e)) ^ ell(e) ^ mul(lu, ell(e)) for e in E))
            z = Lm(cr, pw(u, r)); B.append(tuple(tr(Lm(z, e)) ^ ell(e) for e in E))
        A = np.array(A); B = np.array(B); X = np.array(U); s = rt[M[X[:, 0], X[:, 1]]]
        lhs = M[A[:, None, 0], X[None, :, 0]] ^ M[A[:, None, 1], X[None, :, 1]] ^ M[B[None, :, 0], X[:, None, 0]] ^ M[B[None, :, 1], X[:, None, 1]]
        g = lhs == M[s[:, None], s[None, :]]; assert len(set(g.sum(1))) == 1; best = max(best, int(g.sum()))
    return best, (q+1)**2, (r+1)*(q+1)
for k in (2, 4, 6): b, t, lo = run(k); print(f"{2*k} pairs: classical strategy wins {b}/{t} = {b/t:.4f}; Theorem K promises {lo}/{t}; 2^(-n/4) = {2**(-k/2):.4f}")
