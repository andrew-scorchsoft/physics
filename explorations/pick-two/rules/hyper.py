"""Hypergraph rewriting where each hyperedge is made once and used at most once.

Every hyperedge (token) carries a permanent identity: either "initial number i" or
"output k of event e".  An event is (rule number, ordered tuple of the tokens it uses).
So the same event reached along two different histories is literally the same object, and
a history is just the set of its events plus an order.  Two events conflict directly when
they use a common token.

In a pattern, lower-case names are variables (two variables may match the same node, as in
Wolfram's models) and upper-case names are fixed labels.  A name that appears only on the
right-hand side makes a new node.
"""
import random
import networkx as nx
from networkx.algorithms.isomorphism import DiGraphMatcher


class System:
    def __init__(self, rules, init):
        self.rules = [([tuple(p) for p in l], [tuple(p) for p in r]) for l, r in rules]
        self.init = [tuple(e) for e in init]
        self.tok = {}        # token -> tuple of nodes
        self.src = {}        # token -> event that made it (None if initial)
        self.ev = {}         # (rule, inputs) -> event number
        self.key = []        # event number -> (rule, inputs)
        self.out = []        # event number -> tuple of tokens
        self.depth = []      # event number -> longest causal chain ending here
        self.start = []
        for i, e in enumerate(self.init):
            t = ('i', i)
            self.tok[t], self.src[t] = e, None
            self.start.append(t)

    @staticmethod
    def bind(pat, edge, env):
        if len(pat) != len(edge):
            return None
        env = dict(env)
        for p, n in zip(pat, edge):
            if p.isupper():
                if p != n:
                    return None
            elif env.setdefault(p, n) != n:
                return None
        return env

    def matches(self, state, must=None):
        """All events enabled in a state (a collection of tokens).
        With must given, only those that use at least one token of must."""
        toks = sorted(state, key=str)
        res = []
        for r, (lhs, _) in enumerate(self.rules):
            def rec(i, env, used):
                if i == len(lhs):
                    if must is None or any(t in must for t in used):
                        res.append((r, tuple(used)))
                    return
                for t in toks:
                    if t in used:
                        continue
                    e2 = self.bind(lhs[i], self.tok[t], env)
                    if e2 is not None:
                        rec(i + 1, e2, used + [t])
            rec(0, {}, [])
        return res

    def event(self, key):
        if key in self.ev:
            return self.ev[key]
        r, ins = key
        lhs, rhs = self.rules[r]
        env = {}
        for p, t in zip(lhs, ins):
            env = self.bind(p, self.tok[t], env)
            assert env is not None
        n = len(self.key)
        self.ev[key] = n
        self.key.append(key)
        outs = []
        for k, pat in enumerate(rhs):
            nodes = tuple(p if p.isupper() else env.setdefault(p, ('n', n, p)) for p in pat)
            t = ('e', n, k)
            self.tok[t], self.src[t] = nodes, n
            outs.append(t)
        self.out.append(tuple(outs))
        self.depth.append(1 + max([self.depth[self.src[t]] for t in ins
                                   if self.src[t] is not None], default=0))
        return n

    def graph(self, events):
        """Causal graph: an edge a->b when b uses a token made by a (weight = how many)."""
        g = nx.DiGraph()
        g.add_nodes_from(events)
        for e in events:
            for t in self.key[e][1]:
                s = self.src[t]
                if s is not None:
                    w = g[s][e]['w'] + 1 if g.has_edge(s, e) else 1
                    g.add_edge(s, e, w=w)
        return g

    def run(self, rng, max_events=30, max_depth=None, warm=0):
        """One random history.  warm events are picked with no restriction; after that the
        shallowest enabled events go first, so when it returns with done=True no event of
        depth <= max_depth is enabled.  Later events only make deeper tokens, so the part
        of the causal graph up to max_depth is then final for every fair continuation."""
        state = set(self.start)
        hist = []
        pool = set(self.matches(state))
        while pool:
            if len(hist) >= max_events:
                return hist, state, False
            d = {k: 1 + max([self.depth[self.src[t]] for t in k[1]
                             if self.src[t] is not None], default=0) for k in pool}
            if len(hist) < warm:
                cand = list(pool)
            else:
                m = min(d.values())
                if max_depth is not None and m > max_depth:
                    break
                cand = [k for k in pool if d[k] == m]
            k = rng.choice(sorted(cand, key=str))
            e = self.event(k)
            hist.append(e)
            gone = set(k[1])
            state -= gone
            new = set(self.out[e])
            state |= new
            pool = {q for q in pool if not gone.intersection(q[1])}
            pool |= set(self.matches(state, new))
        return hist, state, True


def same(g, h, weighted=False):
    """Exact test for isomorphism of directed graphs."""
    if g.number_of_nodes() != h.number_of_nodes() or g.number_of_edges() != h.number_of_edges():
        return False
    a = 'w' if weighted else None
    if nx.weisfeiler_lehman_graph_hash(orient(g), edge_attr='o', node_attr='d', iterations=4) != \
       nx.weisfeiler_lehman_graph_hash(orient(h), edge_attr='o', node_attr='d', iterations=4):
        return False
    em = (lambda x, y: x['w'] == y['w']) if weighted else None
    return DiGraphMatcher(g, h, edge_match=em).is_isomorphic()


def orient(g):
    """Undirected copy with depth labels, so the colour-refinement hash sees direction."""
    d = {}
    for v in nx.topological_sort(g):
        d[v] = 1 + max([d[p] for p in g.predecessors(v)], default=0)
    u = nx.Graph()
    for v in g:
        u.add_node(v, d=f"{d[v]},{g.in_degree(v)},{g.out_degree(v)}")
    for a, b in g.edges:
        u.add_edge(a, b, o='1')
    return u


def same_over(g, h, fixed):
    """Isomorphism that also keeps every event in fixed where it is."""
    for x in (g, h):
        for v in x:
            x.nodes[v]['f'] = v if v in fixed else None
    return DiGraphMatcher(g, h, node_match=lambda a, b: a['f'] == b['f'],
                          edge_match=lambda x, y: x['w'] == y['w']).is_isomorphic()


def all_complete(sys, limit=20000, max_events=60):
    """Every complete history of a system that stops, as a set of events. Exhaustive."""
    seen, done, stack = set(), set(), [(frozenset(), frozenset(sys.start))]
    while stack:
        evs, state = stack.pop()
        if evs in seen:
            continue
        seen.add(evs)
        if len(seen) > limit or len(evs) > max_events:
            return None
        ms = sys.matches(state)
        if not ms:
            done.add(evs)
        for k in ms:
            e = sys.event(k)
            stack.append((evs | {e}, (state - set(k[1])) | set(sys.out[e])))
    return done


def classes(sys, histories, weighted=False):
    reps = []
    for h in sorted(histories, key=sorted):
        g = sys.graph(h)
        for r in reps:
            if same(g, r[0], weighted):
                r[1].append(h)
                break
        else:
            reps.append((g, [h]))
    return reps


def random_system(rng, max_lhs=2, max_rhs=3):
    ar = rng.choice([(1,), (2,), (2,), (1, 2), (2, 3), (3,)])
    nl, nr = rng.randint(1, max_lhs), rng.randint(1, max_rhs)
    v = 'xyzuv'[:rng.randint(1, 4)]
    lhs = [tuple(rng.choice(v) for _ in range(rng.choice(ar))) for _ in range(nl)]
    pool = sorted({c for e in lhs for c in e}) + list('pq'[:rng.randint(0, 2)])
    rhs = [tuple(rng.choice(pool) for _ in range(rng.choice(ar))) for _ in range(nr)]
    n = rng.randint(1, 4)
    init = [tuple(rng.randrange(n) for _ in range(rng.choice(ar))) for _ in range(rng.randint(2, 6))]
    return [(lhs, rhs)], init
