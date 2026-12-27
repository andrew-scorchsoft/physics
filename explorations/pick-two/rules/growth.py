"""How fast do causal graphs grow?  Runs the usual step-by-step order: at each step use as
many non-overlapping matches as possible, taking hyperedges oldest first (or shuffled)."""
import math, random, sys


def grow(rules, init, max_events=20000, max_steps=300, rng=None):
    edges = {i: tuple(e) for i, e in enumerate(init)}
    birth = {i: 0 for i in edges}           # depth of the event that made each hyperedge
    nid, node = len(edges), 10**6
    per_step, depth_count, total = [], {}, 0
    while len(per_step) < max_steps and total < max_events:
        order = list(edges)
        if rng:
            rng.shuffle(order)
        index = {}
        rank = {}
        for r, i in enumerate(order):
            rank[i] = r
            e = edges[i]
            index.setdefault(('n', len(e)), []).append(i)
            for p, v in enumerate(e):
                index.setdefault((len(e), p, v), []).append(i)
        used, made, count = set(), [], 0

        def find(lhs, i, env, got):
            if i == len(lhs):
                return env, got
            pat = lhs[i]
            opts = [index.get((len(pat), p, env[c]), []) for p, c in enumerate(pat) if c in env]
            cand = min(opts, key=len) if opts else index.get(('n', len(pat)), [])
            for j in cand:
                if j in used or j in got:
                    continue
                e2, ok = dict(env), True
                for c, v in zip(pat, edges[j]):
                    if e2.setdefault(c, v) != v:
                        ok = False
                        break
                if ok:
                    r = find(lhs, i + 1, e2, got + [j])
                    if r:
                        return r
            return None

        for lhs, rhs in rules:
            for i in order:
                if i in used or len(edges[i]) != len(lhs[0]):
                    continue
                while i not in used:
                    env, ok = {}, True
                    for c, v in zip(lhs[0], edges[i]):
                        if env.setdefault(c, v) != v:
                            ok = False
                    r = find(lhs, 1, env, [i]) if ok else None
                    if not r:
                        break
                    env, got = r
                    used.update(got)
                    count += 1
                    d = 1 + max(birth[j] for j in got)
                    depth_count[d] = depth_count.get(d, 0) + 1
                    for pat in rhs:
                        for c in pat:
                            if c not in env:
                                env[c] = node
                                node += 1
                        made.append((tuple(env[c] for c in pat), d))
        if not count:
            return per_step, depth_count, True
        for i in used:
            del edges[i], birth[i]
        for e, d in made:
            edges[nid], birth[nid] = e, d
            nid += 1
        per_step.append(count)
        total += count
    return per_step, depth_count, False


def kind(per_step, stopped):
    """Rough label from the running total N(t): slope of log N against log t late in the run."""
    if stopped:
        return 'stops', 0
    N, s = [], 0
    for c in per_step:
        s += c
        N.append(s)
    T = len(N)
    if T >= 300:
        a = math.log(N[-1] / N[T // 2 - 1]) / math.log(T / (T // 2))
        return 'power', a
    k = max(3, T // 3)
    ratio = (N[-1] / N[-1 - k]) ** (1 / k)
    s1 = math.log(N[T // 2] / N[T // 4]) / math.log((T // 2 + 1) / (T // 4 + 1))
    s2 = math.log(N[-1] / N[T // 2]) / math.log(T / (T // 2 + 1))
    if s2 > 1.25 * s1 and ratio > 1.1:
        return 'faster than any fixed power so far', ratio
    return 'power', s2


NAMED = {
 'x -> x,x (pure tree)': ([([('x',)], [('x',), ('x',)])], [(1,)]),
 '{x,y} -> {x,z},{z,y}': ([([('x', 'y')], [('x', 'z'), ('z', 'y')])], [(1, 1)]),
 "Wolfram's {x,y},{x,z} -> {x,z},{x,w},{y,w},{z,w}":
   ([([('x','y'),('x','z')], [('x','z'),('x','w'),('y','w'),('z','w')])], [(1,1),(1,1)]),
 "Wolfram's {x,y},{x,z} -> {x,y},{x,w},{y,w},{z,w}":
   ([([('x','y'),('x','z')], [('x','y'),('x','w'),('y','w'),('z','w')])], [(1,1),(1,1)]),
 '{x,y},{z,y} -> {x,z},{y,z},{w,z}':
   ([([('x','y'),('z','y')], [('x','z'),('y','z'),('w','z')])], [(1,1),(1,1)]),
 '{x,y,y},{z,x,u} -> {y,v,y},{y,z,v},{u,v,v} (Wolfram, three-place edges)':
   ([([('x','y','y'),('z','x','u')], [('y','v','y'),('y','z','v'),('u','v','v')])], [(1,1,1),(1,1,1)]),
}

if __name__ == '__main__':
    for name, (rules, init) in NAMED.items():
        p, d, stop = grow(rules, init)
        k, v = kind(p, stop)
        tot = [sum(p[:i+1]) for i in range(len(p))]
        print(f"{name}\n   steps {len(p)}, events {tot[-1]}, running total {tot[:16]}\n   {k} {v:.2f}; "
              f"links per event at most {len(rules[0][0])} in, {len(rules[0][1])} out")
