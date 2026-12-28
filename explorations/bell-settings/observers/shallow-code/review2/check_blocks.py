"""Theorem B block choice (SHALLOW.md section 2, 'Choice of blocks', and the proof of Theorem B).
(1) Arbitrary layout: greedy clusters of size k; check |five-step set| <= l^5, conflicts <= l^10,
    the sets N_f(I_i), I_i = N_b N_f N_b N_f (I'_i), are pairwise disjoint, and M >= n/(k l^10) - 1.
(2) 2D lattice, nearest-neighbour two-qubit gates: cubes of side l0 = 20*D*d, I' = cube less margin 5d;
    check N_f(I) stays in the cube and |I'| >= l0^D / 2."""
import numpy as np, random
random.seed(5)
def fwd(S, layers):
    S = set(S)
    for gates in layers:
        for (u, v) in gates:
            if u in S or v in S: S |= {u, v}
    return S
def bwd(S, layers): return fwd(S, layers[::-1])
def five(x, L): return fwd(bwd(fwd(bwd(fwd({x}, L), L), L), L), L)
def random_layers(n, d, density=1.0):
    layers = []
    for _ in range(d):
        w = list(range(n)); random.shuffle(w)
        pairs = [(w[2*i], w[2*i+1]) for i in range(int(density*n)//2)]
        layers.append(pairs)
    return layers
print("(1) arbitrary layout")
for (n, d, k) in [(3000, 1, 3), (3000, 2, 2)]:
    L = random_layers(n, d); l = 2**d
    F5 = {x: five(x, L) for x in range(n)}
    owner = {}
    for x in range(n):
        for o in F5[x]: owner.setdefault(o, set()).add(x)
    conf = {x: set().union(*(owner[o] for o in F5[x])) for x in range(n)}
    maxF5 = max(len(F5[x]) for x in range(n)); maxconf = max(len(conf[x]) for x in range(n))
    avail = list(range(n)); used = set(); clusters = []
    alive = set(range(n))
    while True:
        cand = [x for x in avail if x in alive][:k]
        if len(cand) < k: break
        clusters.append(cand)
        for x in cand: alive -= conf[x]
    sets = [fwd(bwd(fwd(bwd(fwd(set(c), L), L), L), L), L) for c in clusters]
    disjoint = all(not (sets[a] & sets[b]) for a in range(len(sets)) for b in range(a))
    print(f" n={n} d={d} k={k}: max|F5|={maxF5} (<= l^5={l**5}), max conflicts={maxconf} (<= l^10={l**10}),"
          f" M={len(clusters)} >= n/(k l^10)-1={n/(k*l**10)-1:.2f}, N_f(I_i) disjoint: {disjoint}")
print("(2) 2D lattice")
def grid_layers(side, d):
    idx = lambda r, c: r*side + c
    layers = []
    for t in range(d):
        g = []
        if t % 4 in (0, 1):
            off = t % 2
            for r in range(side):
                for c in range(off, side-1, 2): g.append((idx(r, c), idx(r, c+1)))
        else:
            off = t % 2
            for c in range(side):
                for r in range(off, side-1, 2): g.append((idx(r, c), idx(r+1, c)))
        layers.append(g)
    return layers
for d in [1, 2, 3]:
    D = 2; l0 = 20*D*d; side = l0 + 40   # one full cube plus a border of other wires
    L = grid_layers(side, d)
    r0 = 20; cube = {(r0+r)*side + (r0+c) for r in range(l0) for c in range(l0)}
    Ip = {(r0+r)*side + (r0+c) for r in range(5*d, l0-5*d) for c in range(5*d, l0-5*d)}
    NfI = fwd(bwd(fwd(bwd(fwd(Ip, L), L), L), L), L)
    print(f" d={d}: l0={l0}, |I'|/l0^2={len(Ip)/l0**2:.3f} (>=0.5), N_f(I) inside cube: {NfI <= cube}")
