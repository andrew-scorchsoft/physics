"""Checks for T05-08. Needs only numpy. Takes about half a minute.

  A  reproduce two published results (2603.26075 eq. 23, 2605.26215 eq. 11)
  B  kill test, Markovian: kernels on a lattice, with planted passes and failures
  C  kill test, general: random separable circuits with a classical charge carrier
  D  finite time: two real oscillator-like masses under measure-and-feedback gravity
  E  the bound can be reached, and the numbers quoted in the README

Parts C and D test the trade-off on unentangled starting states only. For entangled starts it is
FALSE: see PROOF.md section 3 and ../referee/attack.py.
"""
import sys
import numpy as np

rng = np.random.default_rng(508)
bad = []


def check(name, ok, note=""):
    print(("ok    " if ok else "FAIL  ") + name + ("   " + note if note else ""))
    if not ok:
        bad.append(name)


# ---------------------------------------------------------------- A
def flow(A, N, V, t, n=4000):
    """dV/dt = A V + V A^T + N by small Runge-Kutta steps."""
    h = t / n
    f = lambda V: A @ V + V @ A.T + N
    for _ in range(n):
        k1 = f(V); k2 = f(V + h/2*k1); k3 = f(V + h/2*k2); k4 = f(V + h*k3)
        V = V + h/6*(k1 + 2*k2 + 2*k3 + k4)
    return V


def lowest_pt(V):
    """Lowest eigenvalue of V^PT + i Omega/2. Order x1,p1,x2,p2, hbar = 1."""
    J = np.array([[0, 1], [-1, 0]]); O = np.kron(np.eye(2), J)
    T = np.diag([1, 1, 1, -1.])
    return np.linalg.eigvalsh(T @ V @ T + 0.5j*O)[0]


worst = 0
for _ in range(20):
    g = rng.uniform(.2, 2); D1, D2 = rng.uniform(.1, 3, 2)
    D12 = rng.uniform(-1, 1)*np.sqrt(D1*D2)*.95
    A = np.zeros((4, 4)); A[0, 1] = A[2, 3] = 1; A[1, 0] = A[3, 2] = -1
    A[1, 2] = A[3, 0] = -g                                   # H = g x1 x2
    N = np.zeros((4, 4)); N[1, 1], N[3, 3] = D1, D2; N[1, 3] = N[3, 1] = D12
    dt = 1e-5
    slope = lowest_pt(flow(A, N, np.eye(4)/2, dt, 4))/dt
    # their eq. (23), rewritten for a momentum variance growing at rate D_a
    want = .25*(D1 + D2 - np.sqrt((D1 - D2)**2 + 4*D12**2 + 4*g*g))
    # at t=0 two eigenvalues are zero, so the lowest is min(want, 0) to first order
    worst = max(worst, abs(slope - min(want, 0)) if want < 0 else 0)
check("A1 published entanglement rate reproduced", worst < 1e-3, f"worst error {worst:.1e}")


def feedback_noise(k1, k2, K, c1, c2):
    """Weakly measure x_j (back-action rate k_j, imprecision 1/4k_j). Outcome j pushes
    the other mass by -K y_j and its own mass by c_j y_j. Momentum noise matrix."""
    n1, n2 = 1/(4*k1), 1/(4*k2)
    return np.array([[k1 + c1**2*n1 + K**2*n2, -K*(c1*n1 + c2*n2)],
                     [-K*(c1*n1 + c2*n2), k2 + c2**2*n2 + K**2*n1]])


dets = []
for _ in range(20000):
    k1, k2 = 10**rng.uniform(-3, 3, 2); K = 10**rng.uniform(-1, 1)
    c1, c2 = rng.uniform(-3, 3, 2)*K
    dets.append(np.linalg.det(feedback_noise(k1, k2, K, c1, c2))/K**2)
check("A2 every local measure-and-feedback model has det D >= K^2 (published bound)",
      min(dets) > 1 - 1e-9, f"smallest det/K^2 = {min(dets):.6f}")


# ---------------------------------------------------------------- B
# Position-diagonal Markov generator: rho(x1x2; y1y2)' = Phi rho. Phi must be
# conditionally positive (CP). No entanglement iff Phi with x2<->y2 swapped is too.
n = 4
pts = [(a, b) for a in range(n) for b in range(n)]


def cond_min(M):
    """Lowest eigenvalue of M on vectors that sum to zero."""
    m = len(M); Q = np.linalg.qr(np.c_[np.ones(m), np.eye(m)[:, 1:]])[0][:, 1:]
    return np.linalg.eigvalsh(Q.T @ ((M + M.conj().T)/2) @ Q)[0]


def kernel(jumps, V):
    """jumps: list of functions L(x1,x2). V: potential of (x1,x2)."""
    L = np.array([[l(*p) for p in pts] for l in jumps]).reshape(len(jumps), -1)
    v = np.array([V(*p) for p in pts])
    G = L.T @ L.conj(); d = np.real(np.diag(G))
    return G - d[:, None]/2 - d[None]/2 - 1j*(v[:, None] - v[None])


def transpose2(P):
    out = np.empty_like(P)
    ix = {p: i for i, p in enumerate(pts)}
    for i, (x1, x2) in enumerate(pts):
        for j, (y1, y2) in enumerate(pts):
            out[i, j] = P[ix[x1, y2], ix[y1, x2]]
    return out


newton = lambda a, b: -1/(a - b + 6)
zero = lambda a, b: 0
s = 3.
site = lambda u, w: ([lambda a, b, j=j: u*(a == j) for j in range(n)]
                     + [lambda a, b, j=j: w*(b == j) for j in range(n)])
loud = kernel(site(s, s), newton)
kicks = kernel([lambda a, b, k=k: np.exp(1j*k*(a - b)) for k in (.3, .7, -1.1)],
               lambda a, b: .8*(a - b))
check("B1 planted pass: loud single-mass noise is seen as non-entangling",
      cond_min(transpose2(loud)) > -1e-9)
check("B2 planted pass: random equal-and-opposite kicks conserve and don't entangle",
      cond_min(transpose2(kicks)) > -1e-9)
check("B3 planted failure: Newton with no noise is caught",
      cond_min(transpose2(kernel([zero], newton))) < -1e-3)
low = []
for _ in range(300):
    m = rng.integers(1, 6)
    tabs = (rng.normal(size=(m, 2*n)) + 1j*rng.normal(size=(m, 2*n)))*10**rng.uniform(-2, 1)
    J = [lambda a, b, t=t: t[a - b + n] for t in tabs]
    low.append(cond_min(transpose2(kernel(J, newton))))
check("B4 300 random momentum-conserving noises all entangle", max(low) < -1e-6,
      f"closest to surviving: {max(low):.2e}")
# interferometer form: rate(rigid shift s) x rate(mass 1 shifted by a) >= omega^2/4
ix = {p: i for i, p in enumerate(pts)}
viol, tight = [], []
for _ in range(4000):
    m = rng.integers(1, 5)
    tabs = rng.normal(size=(m, n, n))*10**rng.uniform(-1, 1)      # real: adds no force
    J = [lambda a, b, t=t: t[a, b] for t in tabs]
    # single-mass noise of random strength added so that some samples don't entangle
    u, w = 10**rng.uniform(-1.5, 1, 2)
    J = J*int(rng.random() < .5) + site(u, w)
    vt = rng.normal(size=2*n)*rng.uniform(0, .5)
    P = kernel(J, lambda a, b: vt[a - b + n])
    if cond_min(transpose2(P)) < -1e-10:
        continue
    rigid = -P[ix[0, 0], ix[1, 1]].real        # (0,0) against (1,1)
    one = -P[ix[0, 1], ix[1, 1]].real          # mass 1 moved, mass 2 at 1
    om = vt[1 + n] - 2*vt[0 + n] + vt[-1 + n]
    viol.append(rigid*one - om**2/4); tight.append(om**2/4/(rigid*one))
check("B5 rigid-pair rate x single-mass rate >= omega^2/4 whenever nothing entangles",
      len(viol) > 200 and min(viol) > -1e-9, f"{len(viol)} cases, tightest ratio {max(tight):.3f}")

# ---------------------------------------------------------------- C
# Finite analogue: integer charges qA, qB, and a classical register holding charge pi.
dA, dB, dC = 3, 3, 3
qA, qB, pi = np.diag(np.arange(dA)*1.), np.diag(np.arange(dB)*1.), np.arange(dC)*1.
IA, IB = np.eye(dA), np.eye(dB)
QA, QB = np.kron(qA, IB), np.kron(IA, qB)


def instrument(d, k):
    """k random Kraus operators on C^d with sum K^dag K = 1. One is near-diagonal at random."""
    M = rng.normal(size=(k*d, d)) + 1j*rng.normal(size=(k*d, d))
    if rng.random() < .5:
        M = M*np.tile(np.eye(d) + .1*rng.random(), (k, 1))
    return np.linalg.qr(M)[0].reshape(k, d, d)


def circuit(rounds):
    """Local operations steered by the register, which each result may move. (z', z, K)."""
    ks = [(z, z, IA, IB) for z in range(dC)]
    for r in range(rounds):
        new = []
        side = r % 2; d = (dA, dB)[side]
        inst = [instrument(d, 2) for _ in range(dC)]
        move = rng.integers(0, dC, size=(dC, 2))
        for (z1, z0, A, B) in ks:
            for o in range(2):
                K = inst[z1][o]
                new.append((move[z1, o], z0, K @ A, B) if side == 0 else (move[z1, o], z0, A, K @ B))
        ks = new
    return [(z1, z0, np.kron(A, B)) for z1, z0, A, B in ks]


def quantities(ks, z, psi):
    """Mean and mean-square change of A's charge and of the total, plus gradients."""
    use = [(z1, K) for z1, z0, K in ks if z0 == z]
    TA = lambda z1: QA + QB + pi[z1]*np.eye(dA*dB)
    H = lambda f: sum(K.conj().T @ f(z1) @ K for z1, K in use)
    one = H(lambda z1: np.eye(dA*dB)); assert np.allclose(one, np.eye(dA*dB))
    ev = lambda O: np.vdot(psi, O @ psi)
    T0 = TA(z)
    EA, ET = H(lambda z1: QA), H(TA)
    VA = ev(H(lambda z1: QA @ QA) - EA @ QA - QA @ EA + QA @ QA).real
    VT = ev(H(lambda z1: TA(z1) @ TA(z1)) - ET @ T0 - T0 @ ET + T0 @ T0).real
    g, m = EA - QA, ET - T0
    grad = lambda Q, O: (1j*ev(Q @ O - O @ Q)).real
    vA, vT = VA - ev(g).real**2, VT - ev(m).real**2
    rhs = .25*(abs(grad(QA, g) - grad(QA, m)) + abs(grad(QB, g)))**2
    EB = H(lambda z1: QB); gB = EB - QB              # the A-B version (Corollary 3.3)
    vB = ev(H(lambda z1: QB @ QB) - EB @ QB - QB @ EB + QB @ QB).real - ev(gB).real**2
    pair.append(vA*vB - .25*(abs(grad(QB, g)) + abs(grad(QA, gB)))**2)
    return vA*vT, rhs, vT


prod = lambda: np.kron(*[(lambda v: v/np.linalg.norm(v))(rng.normal(size=d) + 1j*rng.normal(size=d))
                         for d in (dA, dB)])
gap, rat, pair = [], [], []
for _ in range(400):
    ks = circuit(rng.integers(1, 5))
    for _ in range(3):
        l, r, _ = quantities(ks, rng.integers(dC), prod())
        gap.append(l - r); rat.append(r/l if l > 1e-12 else 0)
check("C1 1200 random separable circuits with a charged classical register obey the bound",
      min(gap) > -1e-9, f"closest ratio {max(rat):.3f}")
check("C1b the same circuits obey Var(A) Var(B) >= (|dg_A/dx_B| + |dg_B/dx_A|)^2/4",
      min(pair) > -1e-9)

# planted failure: exchange Hamiltonian, conserves charge exactly, entangles
E = np.zeros((9, 9), complex)
for a in range(3):
    for b in range(3):
        if a < 2 and b > 0:
            E[3*(a + 1) + b - 1, 3*a + b] += 1
E = E + E.conj().T
w, U = np.linalg.eigh(E); U = U @ np.diag(np.exp(-.4j*w)) @ U.conj().T
l, r, vT = quantities([(z, z, U) for z in range(3)], 0, prod())
check("C2 planted failure: a conserving quantum exchange breaks the bound", l < 1e-12 and r > 1e-3,
      f"left {l:.1e}, right {r:.3f}")
# exact conservation by a separable channel: transfer happens but is blind to position
up = np.zeros((3, 3)); up[1, 0] = up[2, 1] = 1; top = np.diag([0, 0, 1.]); bot = np.diag([1., 0, 0])
ks = []
for z in range(3):
    ks += [(z, z, np.kron(up, up.T))]
    ks += [(z, z, np.kron(np.eye(3)[:, [i]] @ np.eye(3)[[i]], np.eye(3)[:, [j]] @ np.eye(3)[[j]]))
           for i in range(3) for j in range(3) if i == 2 or j == 0]
l, r, vT = quantities(ks, 0, prod())
check("C3 planted pass: conserving separable hand-over of charge, no position dependence",
      abs(vT) < 1e-12 and r < 1e-12)

# ---------------------------------------------------------------- D
# Free masses + feedback gravity V = -K(x1-x2)^2/2, kinetic terms included, any time t.
def evolve(K, D, m1, m2, t, n=800):
    A = np.zeros((4, 4)); A[0, 1], A[2, 3] = 1/m1, 1/m2
    A[1] = [K, 0, -K, 0]; A[3] = [-K, 0, K, 0]
    N = np.zeros((4, 4)); N[np.ix_([1, 3], [1, 3])] = D
    return flow_S(A, t, n), flow(A, N, np.zeros((4, 4)), t, n)


def flow_S(A, t, n):
    S, h = np.eye(4), t/n
    for _ in range(n):
        k1 = A @ S; k2 = A @ (S + h/2*k1); k3 = A @ (S + h/2*k2); k4 = A @ (S + h*k3)
        S = S + h/6*(k1 + 2*k2 + 2*k3 + k4)
    return S


ratios = []
for _ in range(40):
    K = 10**rng.uniform(-1, 1); k1, k2 = K*10**rng.uniform(-3, 1, 2)
    D = feedback_noise(k1, k2, K, K, K)              # own mass pushed back: recoil included
    m1, m2, t = rng.uniform(.3, 3), rng.uniform(.3, 3), 10**rng.uniform(-3, .5)
    S, N = evolve(K, D, m1, m2, t)
    V0 = np.zeros((4, 4))
    for j in (0, 2):                                  # random pure product squeezed states
        r = rng.uniform(-1.5, 1.5); th = rng.uniform(0, np.pi)
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        V0[j:j+2, j:j+2] = R @ np.diag([np.exp(r), np.exp(-r)]) @ R.T/2
    dP = S - np.eye(4)
    eA, eT = np.array([0, 1, 0, 0.]), np.array([0, 1, 0, 1.])
    vA = eA @ (dP @ V0 @ dP.T + N) @ eA; vT = eT @ (dP @ V0 @ dP.T + N) @ eT
    grad = S[1, 0]                                    # d(impulse on 1)/d(x1)
    ratios.append(grad**2/(vA*vT))
check("D1 finite-time bound holds with kinetic energy and long times", max(ratios) <= 1 + 1e-6,
      f"tightest ratio {max(ratios):.3f}")

# ---------------------------------------------------------------- E
r = []
for k in (1, .1, .01, .001):
    D = feedback_noise(k, k, 1, 1, 1); r.append(D[0, 0]*D.sum())
print("      D_1 D_total / (hbar K)^2 as the measurement weakens:", np.round(r, 5))
check("E1 bound is approached by an explicit local model", abs(r[-1] - 1) < 1e-4)

G, hb = 6.67430e-11, 1.054571817e-34
print("\n      equal masses m at distance d along their line, K = 2Gm^2/d^3")
for m, d in ((1e-6, 1e-3), (1e-3, 1e-2), (1e-14, 1e-4)):
    K = 2*G*m*m/d**3
    print(f"      m={m:.0e} kg d={d:.0e} m: hbar K = {hb*K:.2e} N^2/Hz, "
          f"acceleration noise sqrt(hbar K)/m = {np.sqrt(hb*K)/m:.2e} m/s^2/rtHz, "
          f"heating hbar K/2m = {hb*K/2/m:.1e} W")
m, d, a, s = 1e-14, 1e-4, 1e-4/10, 1e-4/10
print(f"      interferometer 1e-14 kg, 100 um apart, 10 um splits: "
      f"omega/2 = {2*G*m*m/d**3*a*s/hb/2:.1e} per second")
print(f"      eq. (36) of 2603.26075 evaluated at its stated benchmark: "
      f"{G*1e-17**2*1e-8/hb/1e-9:.1e} Hz")

m, d, amp = 1.928, .376, 2e-15          # LISA Pathfinder, 2405.05207: below 2 fm/s^2/rtHz per mass
K, S = 2*G*m*m/d**3, (m*amp)**2/2       # halved: one-sided spectrum to variance rate
print(f"      LISA Pathfinder: hbar K = {hb*K:.1e}, single-mass noise {S:.1e}, "
      f"forced total-momentum noise {(hb*K)**2/S:.1e} N^2/Hz")
print("\n" + ("all checks passed" if not bad else "FAILED: " + ", ".join(bad)))
sys.exit(bool(bad))
