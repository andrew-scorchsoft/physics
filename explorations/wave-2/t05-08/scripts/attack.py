"""Second, independent check of the trade-off in PROOF.md section 3: try hard to break it.

Nothing is shared with verify.py. Each channel is applied to explicit state vectors, not
Heisenberg-picture operators, and the gradients come from actually rotating the input
(finite differences). An optimiser then pushes the ratio (right side)/(left side) as high
as it can. Separable channels must stay at or below 1. An entangling control must go above.
Every starting state here is a product state. For entangled starts the bound is FALSE: see PROOF.md
section 3 and ../referee/attack.py.
Needs numpy and scipy. Takes about a minute.
"""
import sys
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(1)
d = 3
q = np.arange(d)*1.0


def iso(x, k):
    M = (x[:k*d*d] + 1j*x[k*d*d:2*k*d*d]).reshape(k*d, d)
    Q, R = np.linalg.qr(M)
    return Q.reshape(k, d, d)


def ket(x):
    v = x[:d] + 1j*x[d:2*d]
    return v/np.linalg.norm(v)


def terms(kraus, a, b):
    """For each branch: output vector plus vectors Q_A K - K Q_A and T K - K T acting on ab."""
    psi = np.kron(a, b); QA = np.kron(q, np.ones(d)); T = QA + np.kron(np.ones(d), q)
    g = m = g2 = m2 = 0.0
    for K, dpi in kraus:
        out = K @ psi
        ca = QA*out - K @ (QA*psi)
        ct = (T + dpi)*out - K @ (T*psi)
        g += np.vdot(out, QA*out).real; m += np.vdot(out, (T + dpi)*out).real
        g2 += np.vdot(ca, ca).real; m2 += np.vdot(ct, ct).real
    g -= np.vdot(psi, QA*psi).real; m -= np.vdot(psi, T*psi).real
    return g, m, g2 - g*g, m2 - m*m


def ratio(kraus, a, b, h=1e-4):
    ph = np.exp(-1j*h*q)
    f = lambda A, B: terms(kraus, A, B)[:2]
    gp, mp = f(ph*a, b); gm, mm = f(ph.conj()*a, b)
    gp2, _ = f(a, ph*b); gm2, _ = f(a, ph.conj()*b)
    ga, ma, gb = (gp - gm)/2/h, (mp - mm)/2/h, (gp2 - gm2)/2/h
    _, _, vA, vT = terms(kraus, a, b)
    return .25*(abs(ga - ma) + abs(gb))**2/(vA*vT + 1e-9)


# A measures (2 results), B reacts and measures (2), A reacts. The register's charge moves
# by a free real amount in each branch, which stands for the field's own momentum.
nA1, nB, nA2 = 2*2*d*d, 2*2*2*d*d, 4*2*1*d*d
size = nA1 + nB + nA2 + 4 + 4*d


def local(x):
    i = 0; K1 = iso(x[i:], 2); i += nA1
    out = []
    KB = [iso(x[i + j*nB//2:], 2) for j in range(2)]; i += nB
    KA = [iso(x[i + j*nA2//4:], 1) for j in range(4)]; i += nA2
    pi = x[i:i + 4]; i += 4
    for o in range(2):
        for p in range(2):
            out.append((np.kron(KA[2*o + p][0] @ K1[o], KB[o][p]), pi[2*o + p]))
    return out, ket(x[i:]), ket(x[i + 2*d:])


best = 0
for trial in range(14):
    x0 = rng.normal(size=size)
    r = minimize(lambda x: -ratio(*local(x)), x0, method="L-BFGS-B",
                 options=dict(maxiter=60, maxfun=60*(size + 1)))
    best = max(best, -r.fun)
    print(f"  separable search {trial}: ratio {-r.fun:.4f}")

E = np.zeros((9, 9))
for i in range(2):
    for j in range(1, 3):
        E[3*(i + 1) + j - 1, 3*i + j] = 1
w, W = np.linalg.eigh(E + E.T)
ctrl = 0
for _ in range(50):
    a, b, th = ket(rng.normal(size=6)), ket(rng.normal(size=6)), rng.uniform(.1, 1)
    ctrl = max(ctrl, ratio([(W @ np.diag(np.exp(-1j*th*w)) @ W.T, 0.0)], a, b))
print(f"best separable ratio {best:.4f} (must not pass 1), entangling control {ctrl:.1e}")
ok = best < 1 + 1e-3 and ctrl > 10
print("passed" if ok else "FAILED")
sys.exit(not ok)
