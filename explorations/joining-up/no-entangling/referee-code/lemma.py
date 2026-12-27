"""Referee's own checks of the no-entangling lemma. Shares no code with ../scripts or ../blind.

1. Time domain. Build the first-order step from kernels M(t-t'), h(t-t') and level systems, and read off every
   entry that the proof uses. This tests signs and factors in (1), (2), (3) and F_21 = -(h+q)*, F_12 = -(h-q).
2. Rule (4) from outside. Draw steps that can't entangle by construction (random local operations with classical
   messages), then use only chances and responses: no M, no K, no n, q or h.
3. Convex programme (needs cvxpy) for the least glow: equation (6), and a sharper form of (5).
"""
import warnings
import numpy as np
warnings.filterwarnings("ignore", message="Solution may be inaccurate")
rng = np.random.default_rng(20261227)
H = lambda a: np.conj(np.swapaxes(a, -1, -2))
cg = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)

def pt2(r, d):
    return r.reshape(d, d, d, d).swapaxes(1, 3).reshape(d*d, d*d)

# ---------------------------------------------------------------- 1. time domain
def part1(trials=12):
    d, w = 3, 2.0                                   # levels 0, a (energy w), c; only 0 and a are resonant at w
    E = np.array([0, w, 3.3]); dt = .2; t = np.arange(-24, 24, dt); g = np.exp(-(t/9)**2/2)
    norm = (g**2).sum()*dt; tt = t[:, None] - t[None, :]
    worst = 0
    for _ in range(trials):
        # M^(v) = B(v) B(v)^+, B smooth in frequency; f(t) = int f^(v) e^{-ivt} dv/2pi
        v = np.linspace(-9, 9, 901); dv = v[1] - v[0]
        B = sum(cg(2, 2)[:, :, None]*np.exp(-(v - c)**2/2/1.3**2) for c in np.linspace(-6, 6, 7))
        Mv = np.einsum('ikv,jkv->ijv', B, B.conj())
        lag = np.arange(-len(t)+1, len(t))*dt; ph = np.exp(-1j*np.outer(lag, v))*dv/2/np.pi
        idx = np.rint(tt/dt).astype(int) + len(t) - 1
        M = [[(ph@Mv[i, j])[idx] for j in range(2)] for i in range(2)]
        hv0 = sum(cg(1)[0]*np.exp(-(v - c)**2/2/1.3**2) for c in np.linspace(-6, 6, 7))
        hl = (ph@hv0).real; h = hl[idx]             # a real force kernel h(t-t')
        ft = lambda f, x: (f*np.exp(1j*x*lag)).sum()*dt
        m12 = ph@Mv[0, 1]; n_, q_ = ft(m12.real, w), ft(m12.imag, w); h_ = ft(hl, w)
        T = []
        for i in range(2):
            a = cg(d, d); a = a + H(a); a = a/np.abs(a[0, 1])
            T.append(np.exp(1j*np.subtract.outer(E, E)[None]*t[:, None, None])*a[None]*g[:, None, None])
        I = np.eye(d); X = [np.array([np.kron(z, I) for z in T[0]]), np.array([np.kron(I, z) for z in T[1]])]
        MX = [[np.einsum('ts,tab->sab', M[i][j], X[i])*dt*dt for j in range(2)] for i in range(2)]
        K = sum(.5*np.einsum('sab,sbc->ac', X[i], MX[i][i]) for i in range(2))
        n = M[0][1].real
        K = K + np.einsum('sab,sbc->ac', X[1], np.einsum('ts,tab->sab', n + 1j*h, X[0]))*dt*dt
        L = lambda r: sum(np.einsum('sab,bc,scd->ad', MX[i][j], r, X[j], optimize=True) for i in range(2) for j in range(2)) - K@r - r@H(K)
        ket = lambda i, j: np.eye(9)[3*i + j]
        op = lambda A, B: np.outer(ket(*A), ket(*B)).astype(complex)
        # trace kept?
        worst = max(worst, abs(np.trace(L(op((0, 0), (0, 0)))))/norm)
        G = [Mv[i, i][np.argmin(abs(v - w))].real for i in range(2)]; A = [Mv[i, i][np.argmin(abs(v + w))].real for i in range(2)]
        r = L(op((1, 0), (1, 0))); R = pt2(r, 3)     # species 1 excited, species 2 empty
        got = [r[0, 0].real, r[4, 4].real, abs(ket(0, 0)@R@ket(1, 1))]
        want = [A[0], G[1], abs(n_ - 1j*h_)]
        r = L(op((0, 1), (0, 1))); R = pt2(r, 3)
        got += [r[4, 4].real, r[0, 0].real, abs(ket(1, 1)@R@ket(0, 0))]; want += [G[0], A[1], abs(n_ + 1j*h_)]
        r = L(op((0, 0), (0, 0))); got += [abs(ket(1, 0)@r@ket(0, 1))]; want += [abs(n_ + 1j*q_)]
        r = L(op((1, 1), (1, 1))); got += [abs(ket(0, 1)@r@ket(1, 0))]; want += [abs(n_ - 1j*q_)]
        tr1 = lambda r: np.einsum('iaib->ab', r.reshape(3, 3, 3, 3)); tr2 = lambda r: np.einsum('aibi->ab', r.reshape(3, 3, 3, 3))
        got += [abs(tr1(L(op((1, 0), (0, 0))))[1, 0]), abs(tr2(L(op((0, 1), (0, 0))))[1, 0])]
        want += [abs(h_ + q_), abs(h_ - q_)]
        worst = max(worst, np.max(abs(np.array(got)/norm - want)/max(want)))
    print(f"1. Time domain, {trials} random laws with memory: largest miss in the 10 entries used by (2) and (4): {worst:.1%} "
          "(finite packets, so not zero)")

# ---------------------------------------------------------------- 2. from outside
def locc_step(d, terms):
    """L from product operations (1+e x_k)(1+e y_k), mean zero. One side kicks unitarily, so the trace is kept."""
    I = np.eye(d); J = []; K = np.zeros((d*d, d*d), complex)
    for x, y in terms:
        a, b = np.kron(x, I), np.kron(I, y); J.append(a + b)
        K += .5*(H(a)@a + H(b)@b) - a@b
        # a@b is the Kraus product's own second-order term; local terms restore the trace of each side
    L = lambda r: sum(j@r@H(j) for j in J) - K@r - r@H(K)
    leak = sum(H(j)@j for j in J) - K - H(K)
    return L, abs(leak).max()

def observed(L, d):
    k = lambda i, j: np.eye(d*d)[d*i + j]
    P = lambda A, B: np.outer(k(*A), k(*B)).astype(complex)
    G1 = np.einsum('ii->', L(P((0, 0), (0, 0))).reshape(d, d, d, d)[1, :, 1, :]).real
    A1 = np.einsum('ii->', L(P((1, 0), (1, 0))).reshape(d, d, d, d)[0, :, 0, :]).real
    G2 = np.einsum('ii->', L(P((0, 0), (0, 0))).reshape(d, d, d, d)[:, 1, :, 1]).real
    F21 = np.einsum('iaib->ab', L(P((1, 0), (0, 0))).reshape(d, d, d, d))[1, 0]
    return G1, A1, G2, abs(F21)

def part2(N=4000):
    d, best, leak = 3, 0, 0
    for _ in range(N):
        terms = []
        for _ in range(rng.integers(1, 5)):
            x, u = cg(d, d)*rng.exponential(), cg(d, d)*rng.exponential(); u = (u - H(u))/2
            terms.append((x, u) if rng.random() < .6 else (u, x))
        L, e = locc_step(d, terms); leak = max(leak, e)
        G1, A1, G2, F = observed(L, d); best = max(best, F/np.sqrt(G2)/(np.sqrt(A1) + np.sqrt(G1)))
    print(f"2. {N} random steps made of local operations and messages (trace kept to {leak:.0e}): "
          f"|F21| / [sqrt(G2)(sqrt(A1)+sqrt(G1))] never above {best:.4f}")
    # push it to the edge: watch 1 with a s- + b s+, kick 2 by the result
    s = np.zeros((3, 3)); s[0, 1] = 1; out = []
    for a, b in ((1, 1), (1, .5), (1, 0), (1, 2)):
        ph = np.exp(2j*np.pi*np.arange(8)/8)/np.sqrt(8)
        T = [(p*(a*s + b*s.T), .7*(np.conj(p)*s.T - p*s)) for p in ph]
        out.append(observed(locc_step(3, T)[0], 3))
    print("   watch 1, kick 2: ratio", [round(float(F/np.sqrt(G2)/(np.sqrt(A1) + np.sqrt(G1))), 4) for G1, A1, G2, F in out], "(1 means that the rule is reached)")
    # not from local operations: a plain exchange breaks the rule, as it should
    I = np.eye(3); Hx = np.kron(s, s.T); Hx = Hx + H(Hx)
    print("   plain exchange force: (G1, A1, G2, |F21|) =", *(round(float(z), 3) for z in observed(lambda r: -1j*(Hx@r - r@Hx), 3)))

# ---------------------------------------------------------------- 3. least glow by convex programme
def part3():
    import cvxpy as cp
    def least(F12, F21, D1, D2):
        h, q = -(np.conj(F21) + F12)/2, (F12 - np.conj(F21))/2
        G1, G2 = cp.Variable(nonneg=True), cp.Variable(nonneg=True); nr, ni = cp.Variable(), cp.Variable()
        A1, A2 = G1 + 2*D1, G2 + 2*D2; cons = [A1 >= 0, A2 >= 0]
        for a, b, z in ((G1, G2, 1j*q), (A1, A2, -1j*q), (A1, G2, -1j*h), (G1, A2, 1j*h)):
            # |n+z|^2 <= a b as a cone
            cons.append(cp.norm(cp.hstack([2*(nr + z.real), 2*(ni + z.imag), a - b])) <= a + b)
        p = cp.Problem(cp.Minimize(G1 + G2), cons); p.solve(solver='CLARABEL', tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10); return p.value
    miss = 0
    for _ in range(150):
        R, D = rng.uniform(-2, 2), rng.uniform(0, 2); F = R + 1j*D; m = abs(F)
        want = m - D if m >= 2*D else m*m/4/D
        miss = max(miss, abs(least(F, F, D, D)/2/want - 1))
    print(f"3. Equation (6), 150 random cases: largest relative miss {miss:.1e}")
    new = lambda F, D: np.hypot(D, abs(F)) - D
    old = lambda F, D: np.sqrt(max(D, 0)**2 + abs(F)**2/4) - max(D, 0)
    lo, eq, rat = 9, 0, []
    for _ in range(150):
        F12, F21 = cg(2); D1, D2 = rng.uniform(-1, 3, 2)
        lo = min(lo, least(F12, F21, D1, D2)/max(new(F21, D1), new(F12, D2)))
        v = least(0, F21, D1, 0); eq = max(eq, v/new(F21, D1)); rat.append(v/old(F21, D1))
    print(f"   Sharper (5), G1+G2 >= sqrt(D1^2+|F21|^2) - D1: two-way laws never below {lo:.4f} of it; "
          f"one-way pull, D2 = 0: at most {eq:.6f} of it (so it's sharp)")
    print(f"   The proof's (5) is too low by a factor between {min(rat):.2f} and {max(rat):.2f}")

if __name__ == "__main__":
    part1(); part2(); part3()
