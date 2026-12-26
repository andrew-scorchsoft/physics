"""Sort small one-rule systems by what their choices do to the causal graph.

no conflict      : no two possible events ever want the same hyperedge (to the depth looked at)
graphs agree     : there are conflicts, but every history gave the same causal graph
graphs differ    : two histories have different causal graphs
For a system that stops, all histories are listed, so the answer is exact.  Otherwise each
history is run until no event of depth <= d is left to do, which fixes that part of the graph
for good; a difference there is final, but agreement only means 'none found to depth d'."""
import random, sys, time
from collections import Counter
import networkx as nx
from hyper import System, all_complete, classes, same, random_system
from growth import grow, kind


def conflict_in(S, hist):
    """Could any possible event rival one in this history?  Looks at every set of hyperedges
    from the history that could be present together, not just those seen together."""
    past = {}
    for e in hist:
        past[e] = {e}
        for t in S.key[e][1]:
            if S.src[t] is not None:
                past[e] |= past[S.src[t]]
    user = {t: e for e in hist for t in S.key[e][1]}
    toks = list(S.start) + [t for e in hist for t in S.out[e]]
    def before(a, b):       # a is used up in the past of b's making
        return a in user and S.src[b] is not None and user[a] in past[S.src[b]]
    have = {S.key[e] for e in hist}
    real = triv = False
    for k in S.matches(toks):
        if k in have:
            continue
        ts = k[1]
        if any(before(a, b) for a in ts for b in ts if a != b):
            continue
        rivals = [set(S.key[user[t]][1]) for t in ts if t in user]
        if not rivals:
            continue         # simply not reached yet
        if all(r == set(ts) for r in rivals):
            triv = True      # same hyperedges, matched the other way round
        else:
            real = True
    return real, triv


def study(rules, init, rng, depth, runs=25, cap=70):
    S = System(rules, init)
    h, _, ok = S.run(rng, max_events=cap)
    if ok:
        H = all_complete(S, limit=3000, max_events=cap)
        if H is not None:
            if len(h) < 2:
                return None
            ends = 'all'
            hs = [sorted(x) for x in H]
            r = [conflict_in(S, x) for x in hs[:40]]
            real, triv = any(a for a, b in r), any(b for a, b in r)
            n = len(classes(S, H))
            if n > 1:
                return ends, 'graphs differ', S, None
            return ends, ('graphs agree' if real else 'graphs agree, only swapped matches'
                          if triv else 'no conflict'), S, None
    gs, real, triv = [], False, False
    for d in range(depth, 1, -1):       # deepest level that fits under the cap
        h, _, ok = S.run(rng, max_events=cap, max_depth=d)
        if ok:
            break
    else:
        return None
    for i in range(runs):
        h, _, ok = S.run(rng, max_events=3 * cap, max_depth=d, warm=rng.choice([0, 0, 2, 5]))
        if not ok:
            continue
        low = [e for e in h if S.depth[e] <= d]
        if i < 4:
            a, b = conflict_in(S, low)
            real, triv = real or a, triv or b
        g = S.graph(low)
        if not any(same(g, x) for x in gs):
            gs.append(g)
            if len(gs) > 1:
                return 'sampled', 'graphs differ', S, d
    if not gs:
        return None
    return 'sampled', ('graphs agree' if real else 'graphs agree, only swapped matches'
                       if triv else 'no conflict'), S, d


def main(N=1500, seed=5):
    rng, t0 = random.Random(seed), time.time()
    tab, gr, ex, done = Counter(), Counter(), {}, 0
    while done < N and time.time() - t0 < 480:
        rules, init = random_system(rng, max_rhs=4)
        r = study(rules, init, rng, depth=6)
        if r is None:
            continue
        done += 1
        ends, c, S, d = r
        tab[(f'{len(rules[0][0])}-input', ends, c)] += 1
        p, dc, stop = grow(rules, init, max_events=3000, max_steps=300)
        k, v = kind(p, stop) if p else ('stops', 0)
        gr[(f'{len(rules[0][0])}-input', k, c)] += 1
        ex.setdefault((ends, c, k), []).append((sum(len(e) for e in rules[0][0] + rules[0][1]) + len(init), rules[0], init, round(v, 2)))
    print(f"{done} systems, {time.time()-t0:.0f}s")
    for k in sorted(tab):
        print("  ", k, tab[k])
    print("growth of the causal graph (usual step order):")
    for k in sorted(gr):
        print("  ", k, gr[k])
    print("smallest of each kind:")
    for k in sorted(ex):
        for e in sorted(ex[k], key=lambda z: z[0])[:2]:
            print("  ", k, e)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1500)
