"""Checks for BRANCHES.md: can every pair of branches be hard to interfere
while the whole state is cheap to undo?

Four parts, each exact state-vector simulation (no sampling):

  A. Oracle model, random f: N inputs -> M labels. Branches psi_y = |S_y>|y>.
     A Grover-type pair test; signal against queries; the proved lower bound
     (Theorem B in BRANCHES.md); spread of the signal over all pairs.
  B. Theorem A (amplitude amplification of the undo circuit) on a random
     brickwork state with label qubits: the swap amplitude must be exactly 1
     after the predicted number of uses of the preparing circuit.
  C. Lemma C (label-controlled branching): V = W X W^dag swaps two branches.
  D. Cluster state on a 2x2 torus written in the X basis of its vertex qubits:
     every pair of sibling branches is related by a Pauli string (Lemma D).

Run:  OPENBLAS_NUM_THREADS=1 python branches.py      (about half a minute)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools
import numpy as np

rng = np.random.default_rng(20261229)


# ----------------------------------------------------------------- part A
def part_a():
    print("=== A. Oracle model: random f, Grover-type pair test ===")
    n0 = 12
    N = 2 ** n0
    eps_list = [0.05, 0.1, 0.2, 0.5]
    for M in [4, 16, 64, 256]:
        f = rng.integers(0, M, size=N)
        sizes = np.bincount(f, minlength=M)
        y, yp = 0, 1
        Sy = (f == y).astype(float); Sy /= np.linalg.norm(Sy)
        Syp = (f == yp).astype(float); Syp /= np.linalg.norm(Syp)
        u = np.ones(N) / np.sqrt(N)
        mark = np.where((f == y) | (f == yp), -1.0, 1.0)

        def G(v):            # phase oracle on {y,y'} then reflection about u
            v = mark * v
            return 2 * u * (u @ v) - v

        # trivial "undo" test: reflection about u, no oracle inside
        triv = 2 * (Sy @ u) * (u @ Syp)
        a = Syp.copy()
        rows = []
        kmax = int(3 * np.sqrt(M)) + 3
        best = 0.0
        for k in range(0, kmax + 1):
            if k > 0:
                a = G(a)
            A1 = abs(Sy @ a)          # <S_y|G^k|S_y'>
            rows.append((k, A1))
        # reverse amplitude <S_y'|G^k|S_y> computed directly
        c = Sy.copy(); rev = [abs(Syp @ c)]
        for k in range(1, kmax + 1):
            c = G(c); rev.append(abs(Syp @ c))
        q = (M - 1)
        Dsize = N - sizes[yp]
        print(f"M={M:4d}  |S_y|={sizes[y]}, |S_y'|={sizes[yp]}, trivial reflection test signal "
              f"{triv:.4f} (2/M={2/M:.4f})")
        for eps in eps_list:
            hit = None
            for k, A1 in rows:
                Delta = 0.5 * (A1 + rev[k])
                if Delta >= eps:
                    hit = (k, Delta); break
            # queries: 2 per phase oracle (compute, phase, uncompute) + 2 for the label
            if hit is None:
                print(f"   eps={eps:4.2f}: not reached by k={kmax}")
                continue
            k, Delta = hit
            Q = 2 * k + 2
            # Theorem B: E[Delta] <= (2Q+1)/sqrt(M-1) + 1/sqrt(|D|)  =>  Q >= ...
            Qlow = max(0.0, ((eps - 1 / np.sqrt(Dsize)) * np.sqrt(q) - 1) / 2)
            print(f"   eps={eps:4.2f}: Grover reaches Delta={Delta:.3f} with {Q:3d} queries "
                  f"(sqrt(eps*M)={np.sqrt(eps*M):5.2f}); proved lower bound {Qlow:5.2f} "
                  f"(eps*sqrt(M)/2={eps*np.sqrt(M)/2:5.2f})")
        # full swap
        dl = [0.5 * (r[1] + rev[r[0]]) for r in rows]
        kswap = next(i for i, d in enumerate(dl) if d >= 0.9)
        print(f"   first Delta >= 0.9: {dl[kswap]:.4f} at k={kswap} Grover steps "
              f"({2*kswap+2} queries; ideal pi/2*sqrt(M/2)={np.pi/2*np.sqrt(M/2):.2f} steps)")

    # every pair, one f: spread of the signal at fixed k
    M = 16
    f = rng.integers(0, M, size=N)
    u = np.ones(N) / np.sqrt(N)
    k = 3
    vals = []
    for y, yp in itertools.combinations(range(M), 2):
        Sy = (f == y).astype(float); Sy /= np.linalg.norm(Sy)
        Syp = (f == yp).astype(float); Syp /= np.linalg.norm(Syp)
        mark = np.where((f == y) | (f == yp), -1.0, 1.0)
        a = Syp.copy(); c = Sy.copy()
        for _ in range(k):
            a = mark * a; a = 2 * u * (u @ a) - a
            c = mark * c; c = 2 * u * (u @ c) - c
        vals.append(0.5 * (abs(Sy @ a) + abs(Syp @ c)))
    vals = np.array(vals)
    print(f"All {len(vals)} pairs, M=16, k=3 Grover steps: Delta min {vals.min():.4f}, "
          f"max {vals.max():.4f}: the algorithm treats every pair alike; no pair is special.")


# ------------------------------------------------- brickwork helpers (B, C)
def haar_u(d):
    z = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2)
    qm, r = np.linalg.qr(z)
    return qm * (np.diag(r) / abs(np.diag(r)))


def apply_2q(psi, g, i, j, n):
    psi = psi.reshape([2] * n)
    psi = np.moveaxis(psi, [i, j], [0, 1])
    sh = psi.shape
    psi = (g @ psi.reshape(4, -1)).reshape(sh)
    return np.moveaxis(psi, [0, 1], [i, j]).reshape(-1)


def apply_1q(psi, g, i, n):
    psi = psi.reshape([2] * n)
    psi = np.moveaxis(psi, i, 0)
    sh = psi.shape
    psi = (g @ psi.reshape(2, -1)).reshape(sh)
    return np.moveaxis(psi, 0, i).reshape(-1)


def brickwork(nq, depth, qubits):
    gates = []
    for t in range(depth):
        for a in range(t % 2, len(qubits) - 1, 2):
            gates.append((haar_u(4), qubits[a], qubits[a + 1]))
    return gates


def run(psi, gates, n, dag=False):
    seq = reversed(gates) if dag else gates
    for g, i, j in seq:
        psi = apply_2q(psi, g.conj().T if dag else g, i, j, n)
    return psi


# ----------------------------------------------------------------- part B
def part_b():
    print("\n=== B. Theorem A: amplified undo circuit swaps the two lightest branches ===")
    n = 10                       # system qubits; qubit n is the amplification ancilla
    ntot = n + 1
    depth = 6
    gates = brickwork(n, depth, list(range(n)))
    for labels in [[0, 5], [0, 3, 6], [0, 3, 6, 9], [0, 2, 4, 6, 8]]:
        z = np.zeros(2 ** ntot, complex); z[0] = 1
        Psi = run(z, gates, ntot)
        idx = np.arange(2 ** ntot)
        bits = lambda q: (idx >> (ntot - 1 - q)) & 1
        lab = np.zeros_like(idx)
        for q in labels:
            lab = 2 * lab + bits(q)
        anc = bits(n)
        M = 2 ** len(labels)
        p = np.array([np.sum(abs(Psi[lab == s]) ** 2) for s in range(M)])
        order = np.argsort(p)
        s1, s2 = order[0], order[1]

        def make_B(s):
            th = np.arcsin(np.sqrt(p[s]))
            k = int(np.ceil(np.pi / (4 * th) - 0.5))
            thp = np.pi / (2 * (2 * k + 1))
            gam = np.arcsin(np.sin(thp) / np.sin(th))
            Ry = np.array([[np.cos(gam), -np.sin(gam)], [np.sin(gam), np.cos(gam)]])
            good = (lab == s) & (anc == 1)

            def A(v, dag=False):
                if dag:
                    v = apply_1q(v, Ry.T, n, ntot)
                    return run(v, gates, ntot, dag=True)
                v = run(v, gates, ntot)
                return apply_1q(v, Ry, n, ntot)

            def Q(v):            # -A S_0 A^dag S_good
                v = np.where(good, -v, v)
                v = A(v, dag=True)
                v[0] = -v[0]
                v = A(v)
                return -v

            def Qdag(v):
                v = -v
                v = A(v, dag=True)
                v[0] = -v[0]
                v = A(v)
                return np.where(good, -v, v)

            def B(v):
                v = A(v)
                for _ in range(k):
                    v = Q(v)
                return v

            def Bdag(v):
                for _ in range(k):
                    v = Qdag(v)
                return A(v, dag=True)
            return B, Bdag, k

        B1, B1d, k1 = make_B(s1)
        B2, B2d, k2 = make_B(s2)
        psi1 = np.where((lab == s1) & (anc == 0), Psi, 0); psi1 /= np.linalg.norm(psi1)
        psi2 = np.where((lab == s2) & (anc == 0), Psi, 0); psi2 /= np.linalg.norm(psi2)
        # move the ancilla to |1>: branch states carry anc=1 in B's output
        X = np.array([[0, 1], [1, 0]])
        psi1a = apply_1q(psi1, X, n, ntot); psi2a = apply_1q(psi2, X, n, ntot)
        z = np.zeros(2 ** ntot, complex); z[0] = 1
        prep_err = 1 - abs(np.vdot(psi1a, B1(z)))
        T12 = abs(np.vdot(psi2a, B2(B1d(psi1a))))
        uses = (2 * k1 + 1) + (2 * k2 + 1)
        triv = 2 * np.sqrt(p[s1] * p[s2])
        print(f"M={M:3d}: lightest weights {p[s1]:.4f},{p[s2]:.4f}; reflection test signal "
              f"{triv:.4f}; amplified swap |<psi2|T|psi1>|={T12:.12f} using U {uses} times "
              f"(bound pi/2*(1/sqrt p1+1/sqrt p2)+4 = "
              f"{np.pi/2*(1/np.sqrt(p[s1])+1/np.sqrt(p[s2]))+4:.1f}); prep error {prep_err:.1e}")


# ----------------------------------------------------------------- part C
def part_c():
    print("\n=== C. Lemma C: label-controlled branching, V = W X W^dag ===")
    nl, nr = 3, 7
    n = nl + nr
    M = 2 ** nl
    c = rng.normal(size=M) + 1j * rng.normal(size=M); c /= np.linalg.norm(c)
    Ws = [brickwork(nr, 5, list(range(nl, n))) for _ in range(M)]
    def W(v, dag=False):
        v = v.reshape(M, -1).copy()
        for s in range(M):
            blk = np.zeros((M, 2 ** nr), complex); blk[s] = v[s]
            out = run(blk.reshape(-1), Ws[s], n, dag=dag).reshape(M, -1)
            v[s] = out[s]
        return v.reshape(-1)
    chi = np.zeros(2 ** nr, complex); chi[0] = 1
    branches = []
    for s in range(M):
        b = np.zeros((M, 2 ** nr), complex); b[s] = chi
        branches.append(W(b.reshape(-1)))
    worst = 1.0
    for s, sp in itertools.combinations(range(M), 2):
        v = W(branches[s], dag=True).reshape(M, -1)
        v2 = np.zeros_like(v); v2[sp] = v[s]; v2[s] = v[sp]   # X^{s xor s'} on the label
        v2 = W(v2.reshape(-1))
        worst = min(worst, abs(np.vdot(branches[sp], v2)))
    print(f"M={M}: min over all pairs of |<psi_s'|W X W^dag|psi_s>| = {worst:.12f}")


# ----------------------------------------------------------------- part D
def part_d():
    print("\n=== D. Cluster state on a 2x2 torus, branches = X-basis vertex outcomes ===")
    L = 2
    V = [(i, j) for i in range(L) for j in range(L)]
    E = [("h", i, j) for i in range(L) for j in range(L)] + [("v", i, j) for i in range(L) for j in range(L)]
    def ends(e):
        t, i, j = e
        return [(i, j), (i, (j + 1) % L)] if t == "h" else [(i, j), ((i + 1) % L, j)]
    nv, ne = len(V), len(E)
    n = nv + ne                     # 12 qubits: vertices first, then edges
    vid = {v: a for a, v in enumerate(V)}
    eid = {e: nv + a for a, e in enumerate(E)}
    idx = np.arange(2 ** n)
    bit = lambda q: (idx >> (n - 1 - q)) & 1
    psi = np.ones(2 ** n) / np.sqrt(2 ** n)
    for e in E:
        for v in ends(e):
            psi = psi * np.where(bit(vid[v]) & bit(eid[e]), -1, 1)
    # Hadamard on vertex qubits: X-basis outcome s_v becomes computational value
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    for v in V:
        psi = apply_1q(psi, H, vid[v], n)
    psi = psi.reshape(2 ** nv, 2 ** ne)
    p = np.sum(abs(psi) ** 2, axis=1)
    states = {}
    for s in range(2 ** nv):
        sv = [(s >> (nv - 1 - a)) & 1 for a in range(nv)]
        par = sum(sv) % 2
        if p[s] > 1e-12:
            states[s] = psi[s] / np.sqrt(p[s])
        assert (p[s] > 1e-12) == (par == 0), "weight should vanish exactly for odd parity"
    print(f"{len(states)} branches of weight {p[list(states)[0]]:.4f} each; odd patterns have weight 0")
    eidx = np.arange(2 ** ne)
    ebit = lambda a: (eidx >> (ne - 1 - a)) & 1
    def X_on(state, edge_list):
        m = 0
        for e in edge_list:
            m |= 1 << (ne - 1 - (eid[e] - nv))
        return state[eidx ^ m]
    def path(v1, v2):               # edges whose boundary is {v1, v2}
        for e in E:
            if set(ends(e)) == {v1, v2}:
                return [e]
        # opposite corners on the 2x2 torus: go through a neighbour
        w = (v1[0], v2[1])
        return path(v1, w) + path(w, v2)
    worst = 1.0
    keys = list(states)
    for s, sp in itertools.combinations(keys, 2):
        diff = s ^ sp
        flipped = [V[a] for a in range(nv) if (diff >> (nv - 1 - a)) & 1]
        edges = []
        for a in range(0, len(flipped), 2):
            edges += path(flipped[a], flipped[a + 1])
        ov = abs(np.vdot(states[sp], X_on(states[s], edges)))
        worst = min(worst, ov)
    print(f"min over all {len(keys)*(len(keys)-1)//2} sibling pairs of "
          f"|<TC_s'|X_P|TC_s>| = {worst:.12f}  (a depth-one Pauli interferes every pair)")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
