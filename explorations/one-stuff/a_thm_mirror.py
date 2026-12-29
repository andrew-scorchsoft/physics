"""Check of the mirror theorem in A-THEOREM.md, section 2.

Two rings of 4 two-level sites face each other. Matter is one excitation of a ring,
carrying quarter-turn angular momentum m. H = H_left + mirror - sum C (Theta C), where
Theta = (swap rings) x (complex conjugation). Claim: for every such H and every time t,
Z(parallel) <= Z(antiparallel), so the parallel pair has the higher effective energy.
Control: flip the sign of the current-current term, which breaks reflection positivity.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

rng = np.random.default_rng(260)
I = np.eye(2); X = np.array([[0, 1], [1, 0.]]); Z = np.diag([1., -1]); Y = np.array([[0, -1j], [1j, 0]])

def op(d):
    out = np.eye(1)
    for j in range(4):
        out = np.kron(out, d.get(j, I))
    return out

def ring(P, Q=None):
    return sum(op({j: P} if Q is None else {j: P, (j + 1) % 4: Q}) for j in range(4))

LOCAL = [ring(X), ring(Z), ring(X, X), ring(Z, Z), np.real(ring(Y, Y)), ring(X, Z)]
CURRENT = ring(X, Y) - ring(Y, X)            # imaginary matrix: odd under conjugation
EYE = np.eye(16)

def hamiltonian(current_sign, scale):
    HL = sum(rng.normal() * L for L in LOCAL)
    H = np.kron(HL, EYE) + np.kron(EYE, HL)
    for _ in range(3):                        # real C, one per site and ring sums
        P, Q = rng.normal(size=2)
        for j in range(4):
            C = op({j: P * X + Q * Z}) * np.sqrt(scale)
            H = H - np.kron(C, C)
    C = ring(X, X) * rng.normal() * np.sqrt(scale) + ring(Z) * rng.normal() * np.sqrt(scale)
    H = H - np.kron(C, C)
    c = CURRENT * np.sqrt(scale) * rng.uniform(0.2, 1)
    # Theta(c) = -c on the other ring, so -c Theta(c) = +c c'. current_sign=+1 is the allowed sign.
    return H + current_sign * np.kron(c, c)

def state(m):
    th = rng_state
    v1 = np.array([np.cos(th), np.sin(th)]); v = np.array([1.])
    for _ in range(4):
        v = np.kron(v, v1)
    s = sum(1j ** (m * j) * op({j: Z}) for j in range(4)) @ v
    return s / np.linalg.norm(s)

def Zt(H, a, b, ts):
    w, U = np.linalg.eigh(H)
    p = np.abs(U.conj().T @ np.kron(a, b)) ** 2
    return np.array([np.sum(p * np.exp(-t * (w - w[0]))) for t in ts])

ts = [0.1, 0.5, 2, 8]
for name, sign in [("allowed sign (reflection positive)", +1), ("control, current sign flipped", -1)]:
    bad = 0; n = 0; worst = -9
    for _ in range(150):
        H = hamiltonian(sign, rng.uniform(0.02, 1.0)); rng_state = rng.uniform(0.2, 1.3)
        par, anti = Zt(H, state(1), state(1), ts), Zt(H, state(1), state(-1), ts)
        r = np.log(par / anti); bad += np.sum(r > 1e-9); n += len(ts); worst = max(worst, r.max())
    print(f"{name}: parallel pair LOWER in {bad} of {n}; largest ln(Z_par/Z_anti) = {worst:.3e}")
