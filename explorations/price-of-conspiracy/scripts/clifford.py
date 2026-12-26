"""Checks for the Clifford game (PROOF.md section 6). Exact enumeration for N = 1, 2, 3 qubits."""
import itertools, math, numpy as np
rng = np.random.default_rng(7)
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]]); Z = np.diag([1, -1]); Y = np.array([[0, -1j], [1j, 0]])
def paulis(N):
    out = {}
    for v in itertools.product(range(4), repeat=N):
        m = np.eye(1)
        for c in v: m = np.kron(m, [I2, X, Z, Y][c])   # bits: 1=x, 2=z, 3=xz
        key = 0
        for c in v: key = key*4+c
        out[key] = m.astype(complex)
    return out
def lagrangians(N, ps):
    keys = [k for k in ps if k]; com = {(a, b): np.allclose(ps[a]@ps[b], ps[b]@ps[a]) for a in keys for b in keys}
    seen = set()
    def grow(gen, group):
        if len(gen) == N: seen.add(frozenset(group)); return
        for k in keys:
            if k not in group and all(com[k, g] for g in gen): grow(gen+[k], group | {g ^ k for g in group})
    if N <= 2: grow([], {0})
    else:   # breadth-first over isotropic subspaces
        layer = {frozenset({0})}
        for _ in range(N):
            nxt = set()
            for S in layer:
                for k in keys:
                    if k not in S and all(com[k, g] for g in S if g): nxt.add(S | {g ^ k for g in S})
            layer = nxt
        seen = layer
    return [sorted(S) for S in seen]
def bases(N, ps, Ls):
    B = []
    for L in Ls:
        gens = []; span = {0}
        for k in L:
            if k not in span: gens.append(k); span |= {g ^ k for g in span}
        states = []
        for s in itertools.product([1, -1], repeat=N):
            pr = np.eye(2**N, dtype=complex)
            for g, e in zip(gens, s): pr = pr@(np.eye(2**N)+e*ps[g])/2
            states.append(pr)
        B.append(states)
    return np.array(B)     # [L, a, d, d]
def bound_mu(N):           # solve mu^3 (d+1)(d+2)(d+4) <= 14 mu + 1/(d+1)^2
    d = 2**N; c = (d+1)*(d+2)*(d+4); r = np.roots([c, 0, -14, -1/(d+1)**2]); return max(x.real for x in r if abs(x.imag) < 1e-9)
def eps_bound(N): d = 2**N; return min(1, bound_mu(N)*d*(d+1)/(d-1))
if __name__ == "__main__":
    for N in (1, 2, 3):
        ps = paulis(N); Ls = lagrangians(N, ps); B = bases(N, ps, Ls); d = 2**N; nL = len(Ls)
        assert nL == math.prod(2**i+1 for i in range(1, N+1))
        V = B.reshape(nL, d, -1); V = np.concatenate([V.real, V.imag], -1)
        best = 0
        for t in range({1: 20, 2: 400, 3: 200}[N]):
            a = rng.integers(0, d, nL); R = V[np.arange(nL), a].sum(0)
            for _ in range(60):
                ch = False
                for l in rng.permutation(nL):
                    R0 = R-V[l, a[l]]; j = int(np.argmax(V[l]@R0))
                    if V[l, j]@R0 > V[l, a[l]]@R0+1e-9: a[l] = j; ch = True
                    R = R0+V[l, a[l]]
                if not ch: break
            best = max(best, R@R/nL**2)
        eps = (best*d-1)*(d+1)/(d-1)
        # exact fourth moment against formula and bound, random traceless M with |tr PM| <= 1/(d+1)
        worst = 0; ferr = 0
        for t in range(300):
            coef = rng.uniform(-1, 1, len(ps))*(rng.random(len(ps)) < rng.choice([.05, .3, 1]))/(d+1)
            M = sum(c*ps[k] for c, k in zip(coef, ps) if k)/d; M = np.asarray(M)
            if np.ndim(M) == 0: continue
            mu = np.trace(M@M).real
            if mu < 1e-14: continue
            m4 = (np.einsum('laij,ji->la', B, M).real**4).mean()
            cyc = lambda A: [np.trace(np.linalg.matrix_power(A, c)).real for c in (1, 2, 3, 4)]
            sym = lambda A: (lambda t1, t2, t3, t4: (t1**4+6*t1**2*t2+3*t2**2+8*t1*t3+6*t4)/24)(*cyc(A))
            sq = sum(sym(P@M) for P in ps.values())/d**2
            f = 24/(d*(d+1)*(d+2)*(d+4))*sym(M)+6/((d+1)*(d+2)*(d+4))*sq
            ferr = max(ferr, abs(f-m4)/m4); worst = max(worst, m4/((14*mu**2+mu/(d+1)**2)/(d*(d+1)*(d+2)*(d+4))))
        print(f"N={N}: {nL} bases. Best consistency found {eps:.4f}, proved bound {eps_bound(N):.4f}. "
              f"Fourth moment: formula error {ferr:.1e}, largest value/bound {worst:.3f}")
    print("\nPairs n | shared m | classical chance at most | bits per winning run | ideal CHSH on n pairs | ideal magic square on n pairs")
    for n in (9, 15, 20, 30, 45, 60, 90, 150):
        w, m = min((2.**-m+(1-2.**-m)*eps_bound(n-m+1), m) for m in range(1, n))
        print(f"{n:4d} | {m:3d} | {w:.2e} | {-math.log2(w):6.2f} | {n*.0462738:5.2f} | {n/2*math.log2(9/8):5.2f}")
