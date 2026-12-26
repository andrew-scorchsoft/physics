"""Referee 4: attacks on Theorem 1, written before reading the printed proof.

Lattice model. The body's ball has n cells of size 1, so V = n. The inside is
two quantum particles of mass 1/2 hopping among the n cells (M = 1, n^2 states)
under random, strong, time-dependent, branch-dependent Hamiltonians. The
density is an operator. The centre is on branch 1 or 2, which toggle between
fully overlapping, half overlapping and apart. K(alpha-beta) = kap.
rho_12 obeys d rho = -i(H1 rho - rho H2) - kap * D * rho (D is elementwise).
"""
import numpy as np, itertools
from scipy.linalg import expm
rng = np.random.default_rng(4)

def herm(d, size):
    a = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))
    return size*(a+a.conj().T)/2

def dens(n, shift, L):
    out = np.zeros((n*n, L))
    for k, (a, b) in enumerate(itertools.product(range(n), repeat=2)):
        out[k, a+shift] += .5; out[k, b+shift] += .5
    return out

def D(m1, m2): return ((m1[:, None, :]-m2[None, :, :])**2).sum(-1)

def step(r, H1, H2, Dm, kap, dt, sub=60):
    U1, U2 = expm(-1j*H1*dt/sub), expm(1j*H2*dt/sub)
    E = np.exp(-kap*Dm*dt/sub/2)
    for _ in range(sub): r = E*(U1@(E*r)@U2)
    return r

def run(n=3, kap=.4, segs=6, size=3., kind='pure'):
    d, L = n*n, 2*n
    m0 = dens(n, 0, L); Ds = {s: D(m0, dens(n, s, L)) for s in (0, 1, n)}
    if kind == 'pure':
        v = rng.normal(size=d)+1j*rng.normal(size=d); v /= np.linalg.norm(v); rin = np.outer(v, v.conj())
    else:
        a = rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)); rin = a@a.conj().T; rin /= np.trace(rin)
    r12, r11, r22 = rin/2, rin/2, rin/2      # product state, contrast 1
    tap, worst = 0, 0
    for _ in range(segs):
        s, dt = rng.choice([0, 1, n]), rng.uniform(.1, .8)
        H1, H2 = herm(d, size*rng.uniform()), herm(d, size*rng.uniform())
        r12 = step(r12, H1, H2, Ds[s], kap, dt)
        r11 = step(r11, H1, H1, Ds[0], kap, dt); r22 = step(r22, H2, H2, Ds[0], kap, dt)
        tap += dt*(s == n)
        f = np.exp(-2*kap*tap/n)                       # M^2/V = 1/n
        tr = 2*abs(np.trace(r12)); tn = 2*np.linalg.svd(r12, compute_uv=False).sum()
        # contrast seen after keeping only runs with a given inside state
        w, u = np.linalg.eigh(herm(d, 1)); q = u.conj().T
        post = max(2*abs((x.conj()@r12@x))/(x.conj()@(r11+r22)@x).real for x in u.T)
        worst = max(worst, tr/f, tn/f, post/f)
    return worst

print('largest (contrast)/(bound), also trace norm and post-selected; must be <= 1')
for kind in ('pure', 'mixed'):
    print(' ', kind, max(run(kind=kind, size=z, n=n) for z in (0., .5, 5., 30.) for n in (2, 3) for _ in range(12)))

# Wording attack: conditional inside states equal, but correlated with the path.
kap, n, t = .4, 2, 1.
d = 2                       # inside: one particle, mass 1, in one of 2 cells
m1 = np.array([[1, 0, 0, 0], [0, 1, 0, 0.]]); m2 = np.array([[0, 0, 1, 0], [0, 0, 0, 1.]])
r12 = np.diag([.25, -.25]).astype(complex)  # half (1+2)|0>, half (1-2)|1>
r11 = np.eye(2)/4*1.0
print('conditional inside states both = 1/2 identity; start contrast', 2*abs(np.trace(r12)))
Z = np.diag([1, -1])        # a unitary on branch 1 only, no loss at all
r = Z@r12
r = r*np.exp(-kap*t*D(m1, m2))
print('end contrast', 2*abs(np.trace(r)), ' bound says', 0.0, ' factor alone', np.exp(-2*kap*t/n))
