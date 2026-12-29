"""D260, A-SECOND.md. Lattice, exact integer arithmetic. D space dimensions, D+1 'photons' A^c_i with momenta E^c_i, Gauss L_c = div E^c.
Part 1 (order k^2): field rules t_0 = Z.M.Z with M a full random symmetric integer matrix over ALL E and B letters (no symmetry assumed),
t_i = -sum_cj E^c_j(x)[F^c_ij(x)+F^c_ij(x-i)] (twice the averaged E x B). We build X with sum A^c_i X^{ac}_i and check
{G_a(x),G_b(y)} = (something)*Gauss + (something)*Bianchi at order k^2.
Part 2 (order k^3): matter's response to a uniform field, for the free lattice scalar of a_dress_dressing.py."""
from collections import defaultdict
import itertools, random, math
import numpy as np
random.seed(5)
def clean(o): return {k: v for k, v in o.items() if v}
def add(o, p, c=1):
    for k, v in p.items(): o[k] = o.get(k, 0)+c*v
    return o
def run(D):
    O = (0,)*D; e = [tuple(int(i == j) for j in range(D)) for i in range(D)]
    ad = lambda x, y, s=1: tuple(a+s*b for a, b in zip(x, y)); neg = lambda x: ad(O, x, -1)
    mv = lambda o, s: {tuple((f, ad(x, s)) for f, x in k): v for k, v in o.items()}
    def mul(l1, l2):
        o = {}
        for a, u in l1.items():
            for b, v in l2.items(): k = tuple(sorted((a, b))); o[k] = o.get(k, 0)+u*v
        return o
    n = D+1; Es = [('E', c, i) for c in range(n) for i in range(D)]; Bs = [('B', c, i, j) for c in range(n) for i in range(D) for j in range(i+1, D)]
    Z = Es+Bs
    def F(c, i, j, x, s=1): return {} if i == j else ({(('B', c, i, j), x): s} if i < j else {(('B', c, j, i), x): -s})
    t0 = {}
    for u in range(len(Z)):
        for v in range(u, len(Z)): add(t0, mul({(Z[u], O): 1}, {(Z[v], O): 1}), random.choice([-3, -2, -1, 1, 2, 3]))
    t = [t0]
    for i in range(D):
        o = {}
        for c in range(n):
            for j in range(D): add(o, mul({(('E', c, j), O): 1}, add(F(c, i, j, O), F(c, i, j, neg(e[i])))), -1)
        t.append(clean(o))
    def stencil(B, E):                                        # {B(u), E(u+d)} = coefficient
        if B[0] != 'B' or E[0] != 'E': return []
        _, c, i, j = B
        if E[1] != c: return []
        return [(e[i], 1), (O, -1)] if E[2] == j else [(e[j], -1), (O, 1)] if E[2] == i else []
    def pieces(o):
        idx = defaultdict(list)
        for (a, b), v in o.items(): idx[a[0]].append((a[1], b, v)); idx[b[0]].append((b[1], a, v))
        return idx
    def kernel(A, B):                                         # {y: {A(0), B(y)}}
        out = defaultdict(dict); ia, ib = pieces(A), pieces(B)
        for la, xs in ia.items():
            for lb, ys in ib.items():
                if la[0] == lb[0]: continue
                st = stencil(la, lb) if la[0] == 'B' else [(neg(d), -w) for d, w in stencil(lb, la)]
                for d, w in st:
                    for sa, ra, u in xs:
                        for sb, rb, v in ys:
                            y = ad(ad(sa, d), sb, -1); k = tuple(sorted((ra, (rb[0], ad(rb[1], y))))); o = out[y]; o[k] = o.get(k, 0)+u*v*w
        return {y: r for y, o in out.items() if (r := clean(o))}
    gauss = lambda c, x: {k: v for i in range(D) for k, v in (((('E', c, i), x), 1), ((('E', c, i), ad(x, e[i], -1)), -1))}
    def bianchi(c, x):
        o = {}
        for i, j, l in itertools.combinations(range(D), 3):
            for (p, q, r), s in (((i, j, l), 1), ((j, l, i), 1), ((l, i, j), 1)): add(o, F(c, q, r, ad(x, e[p]), s)); add(o, F(c, q, r, x, -s))
        return clean(o)
    def excess(i, z):                                         # {P_i, z(0)} minus 2*(symmetric difference) of z; must be Gauss or Bianchi
        o = {}
        for y, q in kernel({((z, O), (('one', 0, 0), O)): 1}, t[i+1]).items():
            for k, v in q.items(): l = [a for a in k if a[0][0] != 'one'][0]; o[l] = o.get(l, 0)-v
        add(o, {(z, e[i]): SG, (z, neg(e[i])): -SG}); o = clean(o)
        if not o: return o
        sites = list(itertools.product(range(-2, 3), repeat=D)); lawf = gauss if z[0] == 'E' else bianchi; c = z[1]
        for coefs in itertools.product((-1, 0, 1), repeat=2):  # combination of the law at two neighbouring sites
            for s1, s2 in itertools.product([p for p in sites if sum(map(abs, p)) <= 2], repeat=2):
                if s1 < s2 or coefs[1] == 0:
                    if not clean(add(add(dict(o), lawf(c, s1), -coefs[0]), lawf(c, s2), -coefs[1])): return o
        raise SystemExit(f'not a constraint: {z} {o}')
    def W(a, i):                                              # constraint part of {t_a(0), P_i}
        o = {}
        for (u, v), w in t[a].items():
            for p, q in ((u, v), (v, u)):
                ex = EX[i, p[0]]
                if ex: add(o, mul({(f, ad(x, p[1])): c for (f, x), c in ex.items()}, {q: 1}), -w)
        return clean(o)
    for SG in (1, -1):
        try: EX = {(i, z): excess(i, z) for i in range(D) for z in Z}; break
        except SystemExit:
            if SG == -1: raise
    def path(s):
        x = O; out = []
        for i in range(D):
            while x[i] != s[i]:
                if s[i] > x[i]: out.append((x, i, 1)); x = ad(x, e[i])
                else: x = ad(x, e[i], -1); out.append((x, i, -1))
        return out
    bk = {(a, b): kernel(t[a], t[b]) for a in range(n) for b in range(n)}
    Wk = {(a, b): W(a, b-1) if b else {} for a in range(n) for b in range(n)}
    for i in range(1, n): Wk[i, 0] = clean({k: -v for k, v in Wk[0, i].items()})
    def split(ker, w):
        U, V = defaultdict(dict), defaultdict(dict); c = {k: -v for k, v in w.items()}
        for y, op in ker.items():
            add(c, op)
            for x, i, s in path(y): add(V[i, x], op, -s)
        groups = defaultdict(lambda: defaultdict(int))
        for (a1, a2), v in clean(c).items(): groups[a1[0], a2[0], ad(a2[1], a1[1], -1)][a1[1]] += v
        for (t1, t2, r), sh in groups.items():
            if sum(sh.values()): return None
            mono = {((t1, O), (t2, r)): 1}
            for s, v in sh.items():
                for x, i, sg in path(s): add(U[i, O], mv(mono, ad(x, e[i])), sg*v); add(V[i, neg(e[i])], mv(mono, x), sg*v)
        return U, V
    sp = {k: split(bk[k], Wk[k]) for k in bk}
    if None in sp.values(): print(f'D={D}: OBSTRUCTED', [k for k in sp if sp[k] is None]); return 1
    def X(a, c, i, y):                                        # twice X^{ac}_i(0,y)
        o = {}; add(o, sp[a, c][1].get((i, y), {}), -1); add(o, mv(sp[c, a][0].get((i, neg(y)), {}), y)); return clean(o)
    bad = terms = 0
    for a in range(n):
        for c in range(n):
            for y in itertools.product(range(-4, 5), repeat=D):
                if sum(map(abs, y)) > 5: continue
                r = {}
                for i in range(D):
                    add(r, mv(X(c, a, i, neg(y)), y)); add(r, mv(X(c, a, i, ad(neg(e[i]), y, -1)), y), -1)
                    o = X(a, c, i, y); terms += len(o); add(r, o, -1); add(r, X(a, c, i, ad(y, e[i], -1)))
                add(r, bk[a, c].get(y, {}), -2)
                if y == O: add(r, Wk[a, c]); add(r, Wk[c, a], -1)
                bad += bool(clean(r))
    print(f'D={D}: energy form has {len(t0)} random terms; brackets failing at order k^2: {bad}; dressing terms {terms}')
    return bad
def part2(m2=1.7):
    # one dimension. q_0 = (1/2)pi^2 + (1/2)m2 f^2 + (1/4)(Df(x)^2+Df(x-1)^2), q_1 = -(1/2)(pi_x+pi_{x+1})(f_{x+1}-f_x). Forms: {(kind1,s1,kind2,s2): coef}
    q0 = {('p', 0, 'p', 0): .5, ('f', 0, 'f', 0): .5*m2}
    for s in (0, -1):
        for a, u in ((s+1, 1), (s, -1)):
            for b, v in ((s+1, 1), (s, -1)): add(q0, {('f', a, 'f', b): u*v/4})
    q1 = {}
    for a in (0, 1):
        for b, v in ((1, 1), (0, -1)): add(q1, {('p', a, 'f', b): -.5*v})
    def symbol(q, k, moment=False):                           # 2x2 symbol h(k) of sum_x q(x), or of i[...] first moment via d/dk
        h = np.zeros((2, 2), complex); ix = {'f': 0, 'p': 1}
        for (a, s, b, r), v in q.items():
            h[ix[a], ix[b]] += v*np.exp(1j*k*(r-s)); h[ix[b], ix[a]] += v*np.exp(1j*k*(s-r))
        return h
    J = np.array([[0, 1], [-1, 0]]); N = 64; x = np.arange(N)-N//2
    def big(q, w):                                            # matrix of sum_x w(x) q(x) on a long open strip
        H = np.zeros((2*N, 2*N))
        for (a, s, b, r), v in q.items():
            for i in range(4, N-4):
                p, l = (a == 'p')*N+i+s, (b == 'p')*N+i+r; H[p, l] += v*w[i]; H[l, p] += v*w[i]
        return H
    JJ = np.kron(J, np.eye(N)); P = big(q1, np.ones(N)); worst = 0; ks = np.linspace(-np.pi, np.pi, 41)
    for q in (q0, q1):
        R = big(q, x)@JJ@P-P@JJ@big(q, x)                    # {first moment of q_c, P_1}, i.e. total dressing sum X^{1c}
        mid = N//2; blk = lambda k: np.array([[sum(R[u*N+mid, v*N+mid+d]*np.exp(1j*k*d) for d in range(-5, 6)) for v in (0, 1)] for u in (0, 1)])
        worst = max(worst, min(max(abs(blk(k)-sg*np.cos(k)*symbol(q, k)).max() for k in ks) for sg in (1, -1)))
    col = lambda f: np.concatenate([f(k).ravel() for k in ks])
    V = np.stack([col(lambda k: symbol(q0, k)), col(lambda k: symbol(q1, k))], 1)
    print(f'Part 2: total dressing equals cos(k)*charge to {worst:.1e}')
    for name, q in (('energy', q0), ('momentum', q1)):
        y = col(lambda k: np.cos(k)*symbol(q, k)); r = y-V@np.linalg.lstsq(V, y, rcond=None)[0]
        print(f'   cos(k)*{name}: fraction outside span(energy, momentum) = {np.linalg.norm(r)/np.linalg.norm(y):.3f}  (0 needed to close at order k^3)')
if __name__ == '__main__':
    assert all(run(D) == 0 for D in (1, 2, 3)); part2()
