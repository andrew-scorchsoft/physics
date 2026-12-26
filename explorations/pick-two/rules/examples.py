"""Hand-made examples, each checked by listing every complete history."""
from itertools import combinations
import networkx as nx
from hyper import System, all_complete, classes, same, same_over


def orders(g):
    """Number of orderings that respect the graph (number of ways to run the history)."""
    memo = {}
    vs = sorted(g)
    past = {v: frozenset(g.predecessors(v)) for v in vs}
    def f(done):
        if len(done) == len(vs):
            return 1
        if done not in memo:
            memo[done] = sum(f(done | {v}) for v in vs if v not in done and past[v] <= done)
        return memo[done]
    return f(frozenset())


def final(S, h):
    t = set(S.start)
    for e in h:
        t |= set(S.out[e])
    for e in h:
        t -= set(S.key[e][1])
    return t


def shape(S, h):
    """Final hypergraph as a labelled bipartite graph, for comparing end states."""
    g = nx.DiGraph()
    for t in final(S, h):
        g.add_node(t, l='edge%d' % len(S.tok[t]))
        for i, n in enumerate(S.tok[t]):
            g.add_node(('v', n), l=n if isinstance(n, str) else 'v')
            m = ('p', t, i)
            g.add_node(m, l='p%d' % i)
            g.add_edge(t, m); g.add_edge(m, ('v', n))
    return g


def report(name, rules, init, quiet=False):
    S = System(rules, init)
    H = all_complete(S)
    C, W = classes(S, H), classes(S, H, True)
    sh = []
    for h in H:
        g = shape(S, h)
        if not any(nx.is_isomorphic(g, k, node_match=lambda a, b: a['l'] == b['l']) for k in sh):
            sh.append(g)
    hs = sorted(H, key=sorted)
    conf = any(set(S.key[a][1]) & set(S.key[b][1]) for a, b in combinations(range(len(S.key)), 2))
    rooted = all(same_over(S.graph(a), S.graph(b), a & b) for a, b in combinations(hs, 2))
    if not quiet:
        print(f"\n{name}\n  complete histories {len(H)}, conflicts {conf}, different causal graphs {len(C)} "
              f"(counting parallel links {len(W)}), different end states {len(sh)}, "
              f"agree with shared past held fixed: {rooted}")
        for g, m in C:
            print(f"    {len(m)} histories, e.g. links {sorted((a, b, d['w']) for a, b, d in g.edges(data=True))}"
                  f" events {g.number_of_nodes()}, ways to order each: {orders(g)}")
    return S, H, C


fuse = [([('x', 'y'), ('y', 'z')], [('x', 'z')])]
path = lambda n: [(i, i + 1) for i in range(n)]
report("Fusion {x,y},{y,z} -> {x,z} on a path of 3 edges", fuse, path(3))
report("Same rule, path of 4 edges", fuse, path(4))
print("\n  path length: histories, different causal graphs, different end states")
for n in range(2, 9):
    S, H, C = report('', fuse, path(n), quiet=True)
    print(f"    {n}: {len(H)}, {len(C)}")

# Label examples: one-place edges with fixed labels A, B, ...
def T(*a):
    return [(x,) for x in a]

report("Outcome held in labels only: D+L -> l, D+R -> r",
       [(T('D', 'L'), T('LL')), (T('D', 'R'), T('RR'))], T('D', 'L', 'R'))


def swap(ticks=3):
    """Root makes a short arm (1 event) and a long arm (3 events), so the shared past has no
    symmetry.  Then two tokens D, E go one way or the other.  'Heavy' arms carry two links per
    step, 'light' ones carry one."""
    R = [(T('ROOT'), T('A0', 'B0')), (T('A0'), T('A')), (T('B0'), T('B1')), (T('B1'), T('B2')), (T('B2'), T('B'))]
    def chain(first, widths, tag):
        """first: tokens used by the opening event; widths: links after each event."""
        cur = first
        for i, w in enumerate(widths):
            nxt = [f"{tag}{i}{c}" for c in 'PQ'[:w]]
            R.append((T(*cur), T(*nxt)))
            cur = nxt
    heavy, light = [2] * ticks, [1] * ticks
    # branch 1: the mass ends up on the short arm (after two light steps), the long arm stays light
    chain(['A', 'D'], [1, 1] + heavy, 'SH')
    chain(['B', 'E'], light, 'LL')
    # branch 2: the mass ends up on the long arm, the short arm stays light
    chain(['A', 'E'], [1, 1] + light, 'SL')
    chain(['B', 'D'], heavy, 'LH')
    return R, T('ROOT', 'D', 'E')

S, H, C = report("Mass goes to the short arm or the long arm", *swap())
a, b = sorted(H, key=sorted)
P = a & b
g = S.graph(P)
auts = sum(1 for _ in nx.isomorphism.DiGraphMatcher(g, g).isomorphisms_iter())
print("  shared past:", sorted(g.edges), "symmetries of it:", auts)
print("  same graph counting parallel links:", same(S.graph(a), S.graph(b), True),
      "; same with shared past fixed:", same_over(S.graph(a), S.graph(b), P))
for h in (a, b):
    G = S.graph(h)
    armA = next(v for v in P if S.tok[S.out[v][0]] == ('A',))
    armB = next(v for v in P if S.tok[S.out[v][0]] == ('B',))
    print("  double links after the short arm:", sum(d['w'] == 2 for x, y, d in G.edges(nx.descendants(G, armA), data=True)),
          " after the long arm:", sum(d['w'] == 2 for x, y, d in G.edges(nx.descendants(G, armB), data=True)))

# The same loophole in a single ordinary rule (found by rooted.py)
r1 = [([('z', 'z'), ('x', 'z')], [('z', 'p'), ('q', 'x')])]
S, H, C = report("One rule {z,z},{x,z} -> {z,p},{q,x} from {0,0},{1,1},{1,1},{1,1},{1,0}", r1,
                 [(0, 0), (1, 1), (1, 1), (1, 1), (1, 0)])
for a, b in combinations(sorted(H, key=sorted), 2):
    if a & b and not same_over(S.graph(a), S.graph(b), a & b):
        for h in (a, b):
            print("   events", [(e, [S.tok[t] for t in S.key[e][1]]) for e in sorted(h)], "links", list(S.graph(h).edges))
        print("   shared events:", sorted(a & b))
        break

# Completion: D -> X, or D -> Y1,Y2 which each take a step.  Two different end states.
base = [(T('D'), T('X')), (T('D'), T('Y1', 'Y2')), (T('Y1'), T('Z1')), (T('Y2'), T('Z2'))]
report("Before completion", base, T('D'))
import random
S = System(base + [(T('X'), T('Z1', 'Z2')), (T('Z1', 'Z2'), T('X'))], T('D'))
rng = random.Random(0)
seen = []
for _ in range(200):
    h, _, ok = S.run(rng, max_events=500, max_depth=8)
    g = S.graph(h)
    if ok and not any(same(g, k) for k in seen):
        seen.append(g)
print("\nAfter adding X <-> Z1,Z2 (every branch can now rejoin): different causal graphs up to depth 8:", len(seen))
for g in seen:
    print("   events at each depth:", [sum(S.depth[v] == d for v in g) for d in range(1, 9)])
