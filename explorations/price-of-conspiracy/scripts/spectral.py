"""Theorem H (PROOF.md 6.5): checks the exact eigenvalue by brute force, checks the bound on real strategies, and prints the paper's numbers."""
import itertools, math, functools, sys, numpy as np
from clifford import eps_bound, paulis, lagrangians, bases
def nu(n, m): return 2*(2**(n-1)-2**(n-m))/((2**(n-1)-1)*(2**(n-m)+1)) if n > 1 else 0.
simple = lambda N: min(1, math.sqrt(15)*2**(-N/2)*(1+2/(2**N-1)))
eps = functools.lru_cache(None)(lambda N: float(eps_bound(N)) if N <= 60 else simple(N))
def omega(n, m, e=None):
    e = eps(n) if e is None else e; v = nu(n, m); return 2.**-m+(1-2.**-m)*(v+(1-v)*e)
def best(n): return min((omega(n, m), m) for m in range(1, n+1))
def subspaces(L, m):
    out = set()
    def grow(S, k):
        if k == 0: out.add(frozenset(S)); return
        for g in L:
            if g not in S: grow(S | {g ^ s for s in S}, k-1)
    grow({0}, m); return out
def kl(w, o): return 0 if w <= o else w*math.log2(w/o)+((1-w)*math.log2((1-w)/(1-o)) if w < 1 else 0)
if __name__ == "__main__":
    rng = np.random.default_rng(3)
    for n in (2, 3):
        ps = paulis(n); Ls = [frozenset(l) for l in lagrangians(n, ps)]; nL = len(Ls)
        for m in range(1, n+1):
            iso = {}
            for i, l in enumerate(Ls):
                for S in subspaces(l, m): iso.setdefault(S, []).append(i)
            # operator for a fixed P: x -> M (containing P) -> y
            P = next(iter(sorted(ps)[1:2])); X = [i for i, l in enumerate(Ls) if P in l]; pos = {i: a for a, i in enumerate(X)}
            T = np.zeros((len(X), len(X))); deg = np.zeros(len(X))
            for S, xs in iso.items():
                if P in S:
                    for i in xs:
                        deg[pos[i]] += 1
                        for j in xs: T[pos[i], pos[j]] += 1/len(xs)
            T /= deg[:, None]; ev = np.sort(np.linalg.eigvalsh((T+T.T)/2))[::-1]
            # bound on random and hill-climbed strategies, with the true consistency of each strategy
            B = bases(n, ps, [sorted(l) for l in Ls]); keys = sorted(ps); sg = np.array([[[np.trace(B[l, a]@ps[k]).real for k in keys] for a in range(2**n)] for l in range(nL)]).round()
            W = np.zeros((nL, 2**n, nL, 2**n), dtype=np.float32) if n == 2 else None
            Mlist = list(iso.items()); worst = -9; top = 0
            def value(sA, sB):
                return np.mean([np.mean(sA[xs].mean(0)[idx]*sB[xs].mean(0)[idx]) for xs, idx in pre])
            pre = [(np.array(xs), np.array([keys.index(k) for k in S])) for S, xs in Mlist]
            cont = np.array([[k in l for k in keys] for l in Ls])
            for t in range(40):
                a = rng.integers(0, 2**n, nL); s = sg[np.arange(nL), a]
                for _ in range(12 if t % 2 else 0):        # move each answer towards the crowd
                    a = np.array([np.argmax(sg[l]@(s.sum(0)-s[l])) for l in range(nL)]) if rng.random() < .5 else np.where(rng.random(nL) < .5, np.argmax(sg@s.sum(0), 1), a); s = sg[np.arange(nL), a]
                psi = s.sum(0)/cont.sum(0); e = np.mean(psi[1:]**2); v = value(s, s); top = max(top, v); worst = max(worst, v-omega(n, m, e))
            print(f"n={n} m={m}: top eigenvalue {ev[0]:.6f}, second {ev[1] if len(ev) > 1 else 0:.6f}, formula {nu(n, m):.6f}. Best value {top:.4f}. Largest (value - bound at that strategy's own consistency) {worst:.4f}")
    print("\nmax of omega(2m,m)*2^m, using the closed form, m=1..200:", round(max((2.**-m+(1-2.**-m)*(nu(2*m, m)+(1-nu(2*m, m))*simple(2*m)))*2.**m for m in range(1, 201)), 4))
    pr2 = lambda n: 2.**(-n/2)+(1-2.**(-n/2))*(simple(n)+2.**(-n/2)*(1-simple(n)))
    print("half-overlap game, largest bound*2^(n/2), n even to 400:", round(max(pr2(n)*2.**(n/2) for n in range(2, 401, 2)), 4), " first n with bound below 1:", next(n for n in range(2, 99, 2) if pr2(n) < 1))
    for n in (6, 9, 15, 20, 30, 45, 60, 90, 120): w, m = best(n); print(f"n={n:3d} m={m:3d} classical <= {w:.3e}  bits {-math.log2(w):6.2f}   CHSH {n*.0462738:5.2f}  squares {n/2*math.log2(9/8):5.2f}")
    print("pairs for 1e-5:", next(n for n in range(3, 99) if best(n)[0] <= 1e-5), " magic squares one after another:", 2*math.ceil(math.log(1e-5)/math.log(8/9)))
    K = lambda n, t: sum(math.comb(n, i)*3**i for i in range(t+1)); win = lambda n, t, p: sum(math.comb(n, i)*p**i*(1-p)**(n-i) for i in range(t+1))
    for p in (.001, .01, .02):
        for n in range(4, 500):
            t = next(t for t in range(n) if win(n, t, p) >= .99)
            if K(n, t)*best(n)[0] <= 1e-5: break
        v = 1-4*p/3; ch = lambda n: n*kl(.5+v*math.sqrt(2)/4, .75)
        b = {n: max((kl(win(n, t, p), K(n, t)*best(n)[0]), t) for t in range(9) if K(n, t)*best(n)[0] < 1) for n in (30, 60)}
        print(f"error {p}: 1e-5 and 99% wins at n={n}, t={t}. " + ", ".join(f"{k} pairs give {b[k][0]:.2f} bits (t={b[k][1]}) against CHSH {ch(k):.2f}" for k in b))
