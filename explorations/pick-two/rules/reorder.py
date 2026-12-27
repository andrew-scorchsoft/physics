"""Part (i): shuffle a history in any way that respects its causal graph, then replay it.

The replay does not use the permanent identities in hyper.py.  It is a second, separate
engine: it keeps a plain list of live hyperedges, gives new nodes fresh numbers in the order
they appear, checks each step against the rule, and works out the causal graph again from
who made what.  The result must be the same causal graph and the same final hypergraph up to
the names of new nodes."""
import random, sys, time
import networkx as nx
from hyper import System, random_system


def replay(S, order):
    """Returns (causal edges, final state, node names) or None if some step is not allowed."""
    fresh = 10**6
    live, maker, where, name = {}, {}, {}, {}
    n = 0
    for i, e in enumerate(S.init):
        live[n], maker[n], where[('i', i)] = e, None, n
        for v in e:
            name[v] = v
        n += 1
    cause = {}
    for ev in order:
        r, ins = S.key[ev]
        lhs, rhs = S.rules[r]
        env = {}
        for p, t in zip(lhs, ins):
            j = where.get(t)
            if j is None or j not in live:
                return None
            env = System.bind(p, live[j], env)
            if env is None:
                return None
        for t in ins:
            j = where[t]
            if maker[j] is not None:
                cause[(maker[j], ev)] = cause.get((maker[j], ev), 0) + 1
            del live[j]
        for k, pat in enumerate(rhs):
            for p in pat:
                if not p.isupper() and p not in env:
                    env[p] = fresh
                    name[('n', ev, p)] = fresh
                    fresh += 1
            live[n] = tuple(p if p.isupper() else env[p] for p in pat)
            maker[n], where[('e', ev, k)] = ev, n
            n += 1
    return cause, sorted(live.values(), key=str), name


def shuffle(g, rng):
    indeg = {v: g.in_degree(v) for v in g}
    ready = sorted(v for v in g if indeg[v] == 0)
    out = []
    while ready:
        v = ready.pop(rng.randrange(len(ready)))
        out.append(v)
        for w in g.successors(v):
            indeg[w] -= 1
            if indeg[w] == 0:
                ready.append(w)
    return out


def main(pairs=1000, shuffles=10, seed=1):
    rng = random.Random(seed)
    t0 = time.time()
    used = good = bad = moved = broken_ok = broken = with_conflict = 0
    ntot = 0
    keep_bad = keep_all = keep_pairs = 0
    while used < pairs:
        rules, init = random_system(rng)
        S = System(rules, init)
        hist, state, _ = S.run(rng, max_events=rng.randint(4, 25), warm=99)
        g = S.graph(hist)
        if len(hist) < 3 or nx.dag_longest_path_length(g) == len(hist) - 1:
            continue                      # nothing to reorder
        used += 1
        ntot += len(hist)
        # was there any choice along the way?
        toks, conflict = set(S.start), False
        for e in hist:
            us = set(S.key[e][1])
            if any(us & set(k[1]) and k != S.key[e] for k in S.matches(toks)):
                conflict = True
                break
            toks = (toks - us) | set(S.out[e])
        with_conflict += conflict
        want = {(a, b): d['w'] for a, b, d in g.edges(data=True)}
        for _ in range(shuffles):
            order = shuffle(g, rng)
            moved += order != hist
            res = replay(S, order)
            ok = res is not None and res[0] == want
            if ok:
                nm = res[2]
                final = sorted((tuple(x if isinstance(x, str) else nm[x] for x in S.tok[t])
                                for t in state), key=str)
                ok = final == res[1] and len(set(nm.values())) == len(nm)
            good += ok
            bad += not ok
        # control 1: an order that breaks one causal link must be refused
        if g.number_of_edges():
            a, b = rng.choice(sorted(g.edges))
            order = [v for v in hist if v != b]
            order.insert(order.index(a), b)
            broken += 1
            broken_ok += replay(S, order) is None
        # control 2: treat a hyperedge that a rule puts straight back as never touched
        r = keeps(S, hist, rng, shuffles)
        if r is not None:
            keep_pairs += 1
            keep_all += shuffles
            keep_bad += r
    print(f"rule/start pairs {used}, mean events {ntot/used:.1f}, pairs that met a conflict {with_conflict}")
    print(f"reorderings tried {good+bad} (order really changed in {moved}): valid with same graph and end state {good}, failed {bad}")
    print(f"control 1, orders breaking a causal link: {broken} tried, {broken_ok} refused")
    print(f"control 2, 'put straight back' edges treated as only read: {keep_pairs} pairs, "
          f"{keep_all} reorderings, {keep_bad} not valid")
    print(f"time {time.time()-t0:.0f}s")


def keeps(S, hist, rng, shuffles):
    """Same events, but a left-hand edge that reappears unchanged on the right keeps its
    identity (it is read, not remade).  Causal links then only run from the event that made
    an edge to one that reads or removes it.  Count reorderings that are no longer allowed."""
    ident, made, info = {t: t for t in S.start}, {t: None for t in S.start}, {}
    any_read = False
    for e in hist:
        r, ins = S.key[e]
        lhs, rhs = S.rules[r]
        spare = {}
        for p, t in zip(lhs, ins):
            spare.setdefault(p, []).append(ident[t])
        uses = [ident[t] for t in ins]
        removed = set(uses)
        new = set()
        for k, p in enumerate(rhs):
            t = S.out[e][k]
            if spare.get(p):
                ident[t] = spare[p].pop()
                removed.discard(ident[t])
                any_read = True
            else:
                ident[t] = t
                made[t] = e
                new.add(t)
        info[e] = (uses, removed, new)
    if not any_read:
        return None
    g = nx.DiGraph()
    g.add_nodes_from(hist)
    for e in hist:
        for t in info[e][0]:
            if made[t] is not None:
                g.add_edge(made[t], e)
    bad = 0
    for _ in range(shuffles):
        live = set(S.start)
        for e in shuffle(g, rng):
            uses, removed, new = info[e]
            if not set(uses) <= live:
                bad += 1
                break
            live = (live - removed) | new
    return bad


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1000)
