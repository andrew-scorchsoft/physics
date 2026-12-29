"""How far lattice matter misses the boost rule [K,P] = iH (D260, A-DRESS.md). Units a = c = hbar = 1.
One-particle band w(k): charges H = w, P = w w' = (w^2)'/2, K = (x w + w x)/2 give [K,P] = i w P'(k)."""
import itertools, math
import numpy as np
from scipy.optimize import linprog

print('1. Best finite range R: P = sum_{n<=R} b_n sin(nk).  Smallest possible max|P\'-1| for |k|<=kc')
for kc in (math.pi/4, math.pi/2, 3*math.pi/4):
    out = []
    for R in (1, 2, 4, 8, 16):
        k = np.linspace(0, kc, 60*R + 200); C = np.cos(np.outer(k, np.arange(1, R + 1)))
        A = np.block([[C, -np.ones((len(k), 1))], [-C, -np.ones((len(k), 1))]])
        r = linprog(np.r_[np.zeros(R), 1], A_ub=A, b_ub=np.r_[np.ones(len(k)), -np.ones(len(k))],
                    bounds=[(None, None)]*R + [(0, None)], method='highs')
        out.append(r.fun)
    print(f'   kc={kc/math.pi:.2f} pi:', ' '.join(f'R={R}: ' + (f'{e:.1e}' if e > 1e-6 else '<1e-6') for R, e in zip((1, 2, 4, 8, 16), out)))
print('   Taylor-tuned: P\'-1 -> -c_R k^(2R), c_R =', [f'{math.factorial(R)**2/math.factorial(2*R):.3g}' for R in (1, 2, 3, 4)])
for R in (1, 2, 3):                                           # check of c_R
    M = np.array([[n**(2*j)*1.0 for n in range(1, R + 1)] for j in range(R)]); b = np.linalg.solve(M, np.eye(R)[0])
    k = 0.05*R; print(f'     R={R}: numerical c_R = {(1 - b @ np.cos(k*np.arange(1, R + 1)))/k**(2*R):.4g}')

print('2. Wave packet in a uniform pull, H = sum (1+gx) rho_x: is dP/dt = -g E ?')
N, m, g, dt = 1600, 0.5, 1e-5, 0.02
x = np.arange(N) - N/2
def P(u, v): return -0.5*np.sum((v + np.roll(v, -1))*(np.roll(u, -1) - u))
def E(u, v): return 0.5*np.sum(v**2 + m*m*u**2 + (np.roll(u, -1) - u)**2)
lb = 1 + g*(x + 0.5)
def force(u):
    f = lb*(np.roll(u, -1) - u); return f - np.roll(f, 1) - (1 + g*x)*m*m*u
for k0 in (0.1, 0.5, 1.0, 1.5, 2.2):
    w = math.sqrt(m*m + 4*math.sin(k0/2)**2); env = np.exp(-x**2/(2*40**2))
    u, v = env*np.cos(k0*x), w*env*np.sin(k0*x); p0, e0 = P(u, v), E(u, v)
    for _ in range(5000):
        v += 0.5*dt*force(u); u += dt*(1 + g*x)*v; v += 0.5*dt*force(u)
    r = (P(u, v) - p0)/(-g*e0*5000*dt)
    print(f'   k={k0}: (dP/dt)/(-gE) = {r:.4f}   cos k = {math.cos(k0):.4f}')

print('3. Spin rings, L=8: independent translation-invariant conserved charges of range <= 3')
L = 8; mul = {(0, 0): (1, 0)}
s = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
for a in range(4):
    for b in range(4):
        M = s[a] @ s[b]
        for c in range(4):
            t = np.trace(s[c] @ M)/2
            if abs(t) > .5: mul[a, b] = (t, c)
def prod(p, q):
    ph, r = 1, []
    for a, b in zip(p, q): t, c = mul[a, b]; ph *= t; r.append(c)
    return ph, tuple(r)
canon = lambda p: min(p[i:] + p[:i] for i in range(L))
def comm(op_h, q):                                            # [H, sum of translates of q]
    out = {}
    for h, c in op_h.items():
        for i in range(L):
            hh = h[i:] + h[:i]; ph, r = prod(hh, q); ph2, _ = prod(q, hh)
            if abs(ph - ph2) > .5: r = canon(r); out[r] = out.get(r, 0) + c*(ph - ph2)
    return out
st = lambda *a: tuple(a) + (0,)*(L - len(a))
basis = sorted({canon(st(*a)) for r in (1, 2, 3) for a in itertools.product(range(4), repeat=r) if a[0] and a[-1]})
def count(H):
    cols = [comm(H, q) for q in basis]; rows = {r: i for i, r in enumerate(sorted({r for c in cols for r in c}))}
    M = np.zeros((len(rows), len(basis)), complex)
    for j, c in enumerate(cols):
        for r, val in c.items(): M[rows[r], j] = val
    return len(basis) - np.linalg.matrix_rank(M, tol=1e-9)
cur = {}                                                      # energy current i[h_x, h_{x+1}] summed, for the first field set
for name, (hx, hz, jz) in {'transverse Ising (free)': (1.3, 0, 0), 'Ising, tilted field': (1.3, .7, 0),
                           'XXZ-type (Jx=Jy, integrable)': (0, 0, 'xxz'), 'XYZ, tilted field': (.4, .7, 'xyz')}.items():
    H = {st(1): -hx, st(3): -hz}
    H.update({'xxz': {st(1, 1): 1., st(2, 2): 1., st(3, 3): .6}, 'xyz': {st(1, 1): 1., st(2, 2): .8, st(3, 3): .6}}.get(jz, {st(3, 3): -1.}))
    H = {a: b for a, b in H.items() if b}
    print(f'   {name:32s} {count(H)} (H itself is 1)')

print('4. Sizes, defect = (k a)^2/2, k = 0.3 GeV, composition contrast 1% (both assumed)')
for n, lim in (('Moon, Al/Fe', 3.9e-14), ('MICROSCOPE, Ti/Pt', 2.7e-15)):
    ka = math.sqrt(2*lim/0.01); print(f'   {n}: ka < {ka:.1e}, 1/a > {0.3/ka:.1e} GeV, a < {ka/0.3*1.973e-16:.1e} m')
print(f'   at the Planck length: {0.01*(0.3/1.22e19)**2/2:.1e}')
