"""Theorem F: every step of the new proof, on all orders with no block of size 3..N-1 (N=5..7), plus a brute count of rankings for N=5,6."""
import itertools, numpy as np
def has_block(s):
    N = len(s)
    return any(max(s[i:i+k])-min(s[i:i+k]) == k-1 for k in range(3, N) for i in range(N-k+1))
for N in (5, 6, 7):
    cnt = bad = brute = maxmove = 0
    for s in itertools.permutations(range(N)):
        if has_block(s): continue
        cnt += 1
        unrel = lambda a, b: a != b and (a < b) != (s[a] < s[b])
        pairs = [(a, b) for a in range(N) for b in range(a+1, N) if unrel(a, b)]
        par = {p: p for p in pairs}
        def f(p):
            while par[p] != p: p = par[p]
            return p
        key = lambda a, b: (min(a, b), max(a, b))
        for a in range(N):
            for b, c in itertools.combinations([x for x in range(N) if unrel(a, x)], 2):
                if not unrel(b, c): par[f(key(a, b))] = f(key(a, c))
        cl = {}
        for p in pairs: cl.setdefault(f(p), []).append(p)
        span = 0; tw = 0
        for C in cl.values():
            pts = {x for p in C for x in p}
            if len(pts) == N:
                span += 1; S = set(C)
                for a, b, c in itertools.combinations(range(N), 3):       # step (d)
                    if unrel(a, b) and unrel(a, c) and unrel(b, c) and sum(p in S for p in ((a, b), (a, c), (b, c))) == 1: bad += 1
            elif len(pts) == 2 and abs(s[C[0][0]]-s[C[0][1]]) == 1 and C[0][1]-C[0][0] == 1: tw += 1
            else: bad += 1
        if span > 1: bad += 1
        if N <= 6:
            n = 0
            for p in itertools.permutations(range(N)):
                pos = [0]*N
                for r, x in enumerate(p): pos[x] = r
                if any(a < b and s[a] < s[b] and pos[a] > pos[b] for a in range(N) for b in range(N)): continue
                # second ranking is forced: related pairs as in P, unrelated pairs reversed
                sc = [sum((pos[b] > pos[a]) if unrel(a, b) else (b < a) for b in range(N) if b != a) for a in range(N)]
                if sorted(sc) != list(range(N)): continue
                n += 1
                d1 = max(max(abs(pos[a]-a), abs(sc[a]-s[a])) for a in range(N)); d2 = max(max(abs(pos[a]-s[a]), abs(sc[a]-a)) for a in range(N))
                maxmove = max(maxmove, min(d1, d2))
            brute += n != 2**(tw+span)
    print(f"N={N}: {cnt} orders, failures of the class claims {bad}" + (f", wrong number of rankings {brute}, largest rank move after a flip {maxmove}" if N <= 6 else ""))
