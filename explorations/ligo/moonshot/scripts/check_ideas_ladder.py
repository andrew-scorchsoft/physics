"""Check of the counterexample to T15-104: free oscillators plus spectator states.

1. Counting. With driven oscillators at frequencies n in a set S and g^N states at level N, the
   spectator numbers are the coefficients of prod_{n in S}(1 - x^n)/(1 - g x). For whole g >= 2 the
   cyclotomic identity 1/(1 - g x) = prod_n (1 - x^n)^(-L(n)), with L(n) >= 1 the number of Lyndon
   words, shows they are never negative. We check that numerically, and with several wave channels.
2. A small explicit ladder with 2^N states per level: how much of the return survives a hard push
   when the drive also stirs the spectators with relative strength eta.
"""
import numpy as np
from scipy.sparse import csr_matrix, kron, diags, identity
from scipy.sparse.linalg import expm_multiply


def lyndon(g, n):
    mob = lambda k: 0 if any(k % (p*p) == 0 for p in range(2, k + 1)) else (-1)**sum(k % p == 0 and all(p % q for q in range(2, p)) for p in range(2, k + 1))
    return sum(mob(d)*g**(n//d) for d in range(1, n + 1) if n % d == 0)//n


def spectators(g, freqs, top, channels=1):
    s = [g**N for N in range(top + 1)]
    for n in list(freqs)*channels:
        for N in range(top, n - 1, -1): s[N] -= s[N - n]
    return s


def product_from_lyndon(g, top, driven):
    out = [1] + [0]*top
    for n in range(1, top + 1):
        for _ in range(lyndon(g, n) - (n in driven)):
            for N in range(n, top + 1): out[N] += out[N - n]
    return out


def states(top, freqs=(1, 3, 5, 7, 9, 11)):
    """Basis of the explicit ladder: oscillator numbers plus a spectator label."""
    sp = spectators(2, range(1, top + 1, 2), top); osc = [(0,)*len(freqs)]
    for i, n in enumerate(freqs):
        osc = [o[:i] + (k,) + o[i+1:] for o in osc for k in range((top - sum(a*b for a, b in zip(o, freqs)))//n + 1)]
    basis = [(o, e, j) for o in osc for e in range(top + 1 - sum(a*b for a, b in zip(o, freqs))) for j in range(sp[e])]
    E = np.array([sum(a*b for a, b in zip(o, freqs)) + e for o, e, _ in basis]); return basis, E, freqs


def drive(basis, freqs):
    idx = {b: i for i, b in enumerate(basis)}; r, c, v = [], [], []
    for (o, e, j), i in idx.items():
        for a, n in enumerate(freqs):
            t = idx.get((o[:a] + (o[a] + 1,) + o[a+1:], e, j))
            if t is not None: r += [t, i]; c += [i, t]; v += [np.sqrt((o[a] + 1)/n)]*2
    return csr_matrix((v, (r, c)), shape=(len(basis),)*2)


def stirrer(E, rng):
    """Random links between levels an odd number of steps apart, strengths falling like the drive's."""
    d = len(E); gap = E[:, None] - E[None, :]; g = np.abs(gap).astype(float)
    ok = (np.abs(gap) % 2 == 1)
    M = np.where(ok, rng.standard_normal((d, d))/np.sqrt(np.maximum(g, 1)*2.0**np.maximum(E[:, None], E[None, :])), 0)
    M = np.triu(M); return M + M.T


def corr(x, E, psi, F, s):
    """Response just after the tap (s small) or near half a period, i<[x(s), x(0)]>, kick at pi/3."""
    ph = lambda t, v: np.exp(-1j*E*t)*v
    def run(v):
        if s <= np.pi/3 or not F: return ph(s, v)
        return ph(s - np.pi/3, expm_multiply(-1j*F*x, ph(np.pi/3, v)))
    p, q = run(psi), run(x @ psi); w = np.abs(p)**2; e0 = (np.abs(psi)**2*E).sum()
    return -2*np.vdot(p, x @ q).imag, np.sqrt((w*(E - e0)**2).sum()), w[E >= E.max() - 1].sum()


def main():
    for g in (2, 3, 4):
        odd = spectators(g, range(1, 401, 2), 400); every = spectators(g, range(1, 401), 400)
        print(f"g={g}: smallest spectator number to level 400: odd lines {min(odd)}, every line {min(every)}; first few {odd[:9]}")
        t = 9; assert product_from_lyndon(g, t, set(range(1, t + 1, 2))) == odd[:t+1]
        assert product_from_lyndon(g, t, set(range(1, t + 1))) == every[:t+1]
        assert all(lyndon(g, n) >= 1 for n in range(1, 41))
    for ch in (1, 2, 3, 10):
        s = spectators(2, range(1, 401, 2), 400, ch); neg = [i for i, v in enumerate(s) if v < 0]
        print(f"g=2, {ch} wave channels: levels with a negative count: {len(neg)}, last {neg[-1] if neg else None}")
    # 8 pi: exp(A/4) isn't whole, so use its whole part
    from mpmath import mp, exp, pi, floor
    mp.dps = 400; s = [int(floor(exp(2*pi*N))) for N in range(121)]
    for n in range(1, 121, 2):
        for N in range(120, n - 1, -1): s[N] -= s[N - n]
    print("8 pi, whole part of exp(A/4), to level 120: smallest spectator number", min(s))
    rng = np.random.default_rng(1); top = 11
    basis, E, fr = states(top); print("explicit ladder: states per level", np.bincount(E))
    x0 = drive(basis, fr); W = stirrer(E, rng)
    v = np.zeros(len(E), complex); k = E == 3; v[k] = rng.standard_normal(k.sum()) + 1j*rng.standard_normal(k.sum()); v /= np.linalg.norm(v)
    W *= np.linalg.norm(x0 @ v)/np.linalg.norm(W @ v)
    print("eta  kick  response near half a period over unkicked   rms levels moved   weight at the top two levels")
    for eta in (0, .1, .3, 1, None):
        x = x0.toarray() + eta*W if eta is not None else W
        if eta == 0: x = x0
        s = np.pi*0.9; c0 = corr(x, E, v, 0, s)[0]
        for F in (.3, .6, .9):
            c, mv, edge = corr(x, E, v, F, s); print(f"{'only' if eta is None else eta}  {F}  {c/c0:.3f}  {mv:.2f}  {edge:.3f}")


if __name__ == "__main__":
    main()
