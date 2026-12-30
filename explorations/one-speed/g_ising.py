"""D269 - 29 December 2026 - Claude Code agent, sign-and-fingerprint solver.
Interacting test with one bit per site: square Ising model, neighbour coupling K1 and diagonal coupling K2 = r K1.
Positive one-step operator along both axes when K1+2K2 cos k >= 0, i.e. r <= 1/2.
At the critical point the lowest odd levels with momentum 2 pi n/L (n=1,2) give E(k) = k + c k^3; lambda = -c.
The term linear in n (finite-size shift) drops out of (E2 - 2 E1)/6.
"""
import numpy as np
from scipy.optimize import brentq
def setup(L):
    n = 1 << L; s = 1-2*((np.arange(n)[:, None] >> np.arange(L)) & 1).astype(np.int8)
    rot = ((np.arange(n) << 1) | (np.arange(n) >> (L-1))) & (n-1)
    seen = np.full(n, -1); reps = []
    for a in range(n):
        if seen[a] < 0:
            o = [a]; b = rot[a]
            while b != a: o.append(b); b = rot[b]
            seen[o] = len(reps); reps.append(o)
    return s, reps
def levels(L, K1, r, S, want=("e0", "o0", "o1", "o2")):
    s, reps = S; si = s.astype(float); D = np.exp(.5*K1*(si*np.roll(si, 1, 1)).sum(1)); full = (1 << L)-1
    R = np.array([o[0] for o in reps]); per = np.array([len(o) for o in reps])
    # rows: representatives; columns: all states
    W = np.exp(K1*si[R]@si.T+K1*r*si[R]@(np.roll(si, 1, 1)+np.roll(si, -1, 1)).T)*D[R][:, None]*D[None]
    out = {}
    for q in want:
        m = int(q[1]); keep = [i for i in range(len(R)) if (m*per[i]) % L == 0]
        M = np.zeros((len(keep), len(keep)), complex)
        for b, j in enumerate(keep):
            o = np.array(reps[j]); ph = np.exp(2j*np.pi*m*np.arange(len(o))/L)
            M[:, b] = (W[np.ix_(keep, o)]*ph).sum(1)/np.sqrt(per[j])*np.sqrt(per[keep])
        P = np.zeros_like(M); idx = {j: b for b, j in enumerate(keep)}; lab = {}
        for j, o in enumerate(reps):
            for t, a in enumerate(o): lab[a] = (j, t)
        for b, j in enumerate(keep):
            i, t = lab[full ^ reps[j][0]]; P[idx[i], b] = np.exp(-2j*np.pi*m*t/L)
        sgn = 1 if q[0] == 'e' else -1; ev, X = np.linalg.eigh((P+P.conj().T)/2); X = X[:, abs(ev-sgn) < 1e-8]
        H = X.conj().T@M@X; out[q] = -np.log(np.linalg.eigvalsh((H+H.conj().T)/2)[-1])
    return out
# brute-force check of the sector code: full 2^6 matrix, no symmetry used
def brute(L, K1, r):
    n = 1 << L; s = 1.-2*((np.arange(n)[:, None] >> np.arange(L)) & 1); D = np.exp(.5*K1*(s*np.roll(s, 1, 1)).sum(1))
    T = D[:, None]*D*np.exp(K1*s@s.T+K1*r*s@(np.roll(s, 1, 1)+np.roll(s, -1, 1)).T); return np.sort(-np.log(np.maximum(np.linalg.eigvalsh(T), 1e-300)))
b = brute(6, .27, .45); l = levels(6, .27, .45, setup(6))
print("largest mismatch with brute force:", max(abs(b-x).min() for x in l.values()), " smallest eigenvalue of T:", np.exp(-b[-1]))
Ss = {L: setup(L) for L in (6, 8, 10, 12)}
print(" r     K1c        L   speed (E1 L/2pi)   lambda estimate")
for r in (0, .1, .2, .3, .4, .5):
    f = lambda K, L: (lambda l: (l["o0"]-l["e0"])*L/(2*np.pi)-1/8)(levels(L, K, r, Ss[L], ("e0", "o0")))
    Kc = brentq(f, .2, .5, args=(10,), xtol=1e-11)
    if r == 0: Kc = .5*np.log(1+2**.5)
    lams = []
    for L in Ss:
        l = levels(L, Kc, r, Ss[L]); h = 2*np.pi/L; e1, e2 = l["o1"]-l["o0"], l["o2"]-l["o0"]
        lams.append(-(e2-2*e1)/6/h**3); print(f"{r:.1f}  {Kc:.7f}  {L:2d}   {e1/h:.6f}   {lams[-1]:+.5f}")
    if r:                                          # how much does the choice of K1c matter?
        for q in (8, 12):
            K = brentq(f, .2, .5, args=(q,), xtol=1e-11); l = levels(12, K, r, Ss[12])
            print(f"      K1c from L={q}: {K:.7f}, lambda at L=12: {-(l['o2']-2*l['o1']+l['o0'])/6/(2*np.pi/12)**3:+.5f}")
    x = np.array([1/L**2 for L in Ss]); print("      extrapolated in 1/L^2 (last three):", f"{np.polyfit(x[1:], lams[1:], 2)[-1]:+.4f}", " tree value", f"{1/12-r/(1+2*r)/2:+.4f}")
