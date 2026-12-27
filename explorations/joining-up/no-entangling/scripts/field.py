"""A small field: two scalar species on a ring, T_i(x) = :chi_i^2:, switched on for a finite time.

Each species keeps the vacuum and all pairs of quanta with ring momentum -1, 0, 1. The first-order step is built
from frequency-by-frequency kicks, so memory is included. The average law is relativistic: pull F and drag D
depend only on s = w^2 - k^2 (and the sign of w for drag). Noise is 'level' times the least that Lemma 1 allows.
Question: does the step entangle the vacuum? Excited matter? Random product inputs?
"""
import numpy as np, itertools
from four_rates import pt, lowest, dag
rng = np.random.default_rng(3)
m, Ring, tau = 1.0, 6.0, 4.0
ks = [-1, 0, 1]
E1 = lambda j: np.sqrt(m*m + (2*np.pi*j/Ring)**2)

def species():
    """Matrix of :chi^2:(P) between vacuum and pairs, with ring momentum and energy of each state."""
    N = 3                                                                 # up to two quanta in each mode
    a1 = np.diag(np.sqrt(np.arange(1, N)), 1)
    def mode(i):
        out = np.eye(1)
        for j in range(3): out = np.kron(out, a1 if i == j else np.eye(N))
        return out
    a = [mode(i) for i in range(3)]
    occ = list(itertools.product(range(N), repeat=3))
    keep = [i for i, o in enumerate(occ) if sum(o) in (0, 2)]
    mom = np.array([sum(n*k for n, k in zip(occ[i], ks)) for i in keep])
    en = np.array([sum(n*E1(k) for n, k in zip(occ[i], ks)) for i in keep])
    O = np.zeros((27, 27))
    for i, k in enumerate(ks):
        for j, l in enumerate(ks):
            c = 1/np.sqrt(4*E1(k)*E1(l))
            O += c*(a[i]@a[j] + a[i].T@a[j].T + 2*a[i].T@a[j])
    return O[np.ix_(keep, keep)], mom, en

O, mom, en = species(); d = len(O)
W = np.arange(0, 8.01, .25)
fhat = lambda x: np.exp(-(x*tau)**2/4)

def X(P, w):
    return O * (mom[:, None] - mom[None, :] == P) * fhat(w - (en[:, None] - en[None, :]))

def build(level, drag, kind):
    """kind: 'real' pull with drag = drag*|F|;  'friction': F = i|F|, drag |F|."""
    terms = []
    for P in range(-2, 3):
        for w in W:
            if w == 0 and P <= 0: continue
            s = w*w - (2*np.pi*P/Ring)**2
            F = 1/(1 + abs(s))                                             # a smooth function of s alone
            sg = 1 if s > 0 else 0
            if kind == 'real':  R, D = F, drag*F*sg
            else:               R, D = (0, F) if sg else (F, 0)
            if R*R >= 3*D*D: G, n = np.sqrt(R*R + D*D) - D, 0
            else:            G = (R*R + D*D)/(4*D); n = D - G
            G, A = level*G, level*G + 2*D
            u = max(n - D, -G)                                             # keeps the output positive
            v = u + 2*D                                                    # v - u = 2D fixes the pull
            x = X(P, w)
            if abs(x).max() < 1e-9: continue
            a, b = np.kron(x, np.eye(d)), np.kron(np.eye(d), x)
            terms.append((a, b, G, A, u, v, -R))
    return terms

def L(terms, r):
    out = np.zeros_like(r, complex)
    for a, b, G, A, u, v, h in terms:
        ad, bd = a.T, b.T
        for p, q, c in ((a, a, G), (b, b, G), (a, b, u), (b, a, u), (ad, ad, A), (bd, bd, A), (ad, bd, v), (bd, ad, v)):
            if c: out += c * p @ r @ q.T
        H = h*(ad@b + bd@a)
        K = 1j*H + .5*(G*(ad@a + bd@b) + A*(a@ad + b@bd) + u*(bd@a + ad@b) + v*(b@ad + a@bd))
        out -= K@r + r@dag(K)
    return out

if __name__ == "__main__":
    vac = np.eye(d)[0]
    print(f"each species: {d} states; energies {np.unique(np.round(en, 2))}")
    print(f"{'law':28}{'noise/least':>12}{'vac,vac':>10}{'pair,vac':>10}{'random':>10}{'positive?':>11}{'glow':>9}")
    for name, kind, drag in (("real pull, no drag", 'real', 0), ("real pull, drag 3|F|", 'real', 3), ("pure friction", 'friction', 0)):
        for level in (1.0, 0.8, 0.5):
            T = build(level, drag, kind)
            def go(s1, s2):
                psi = np.kron(s1, s2).astype(complex); r = L(T, np.outer(psi, psi.conj()))
                return lowest(pt(r, d, d), np.kron(s1, s2.conj())), lowest(r, psi), np.trace(r).real
            v0 = go(vac, vac)
            r0 = L(T, np.outer(np.kron(vac, vac), np.kron(vac, vac)).astype(complex))
            glow = -r0[0, 0].real
            pv = [go(np.eye(d)[i], vac) for i in range(1, d)]
            rnd = [go(*[(lambda z: z/np.linalg.norm(z))(rng.normal(size=d) + 1j*rng.normal(size=d)) for _ in 'ab']) for _ in range(12)]
            allp = min(x[1] for x in [v0] + pv + rnd)
            print(f"{name:28}{level:12.1f}{v0[0]:10.4f}{min(x[0] for x in pv):10.4f}{min(x[0] for x in rnd):10.4f}{allp:11.4f}{glow:9.4f}")
