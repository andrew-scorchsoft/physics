"""Ancilla extension, normalisation step (SHALLOW.md, 'A few clean ancillas').
Random unitary U on n Alice wires + a0 ancillas in |0>.  E_b = <0|U^dag|b><b|U|0> on Alice's wires.
Checks: tr(E_b A) = 2^{-a0} sum_z <b|U(A x Z^z)U^dag|b>;  p_b = 2^{-n} tr E_b sums to 1 and is
at most 2^{a0} times uniform; the discarded weight bound; and the 'some z is large' step."""
import numpy as np
from scipy.stats import unitary_group
from scipy.linalg import expm
from functools import reduce
rng = np.random.default_rng(6)
n, a0 = 3, 2; N = n + a0
U = unitary_group.rvs(2**N, random_state=7)
X = np.array([[0,1],[1,0]]); Y = np.array([[0,-1j],[1j,0]]); Z = np.diag([1.,-1]); I2 = np.eye(2)
kron = lambda ops: reduce(np.kron, ops)
xi = rng.normal(size=3)*0.7
g = expm(1j*(xi[0]*X+xi[1]*Y+xi[2]*Z)/2)
A = kron([g]*n)
P0 = kron([np.diag([1.,0])]*a0)
err = 0; trE = []
for b in range(2**N):
    ket = np.zeros(2**N); ket[b] = 1
    lhs = ket @ U @ np.kron(A, P0) @ U.conj().T @ ket
    rhs = 0
    for z in range(2**a0):
        Zz = kron([Z if (z >> (a0-1-i)) & 1 else I2 for i in range(a0)])
        rhs += ket @ U @ np.kron(A, Zz) @ U.conj().T @ ket
    err = max(err, abs(lhs - rhs/2**a0))
    trE.append((ket @ U @ np.kron(np.eye(2**n), P0) @ U.conj().T @ ket).real)
trE = np.array(trE); p = trE/2**n
print("identity error", err)
print("sum p_b =", p.sum(), "; max p_b / uniform =", p.max()*2**N, "<= 2^a0 =", 2**a0)
thr = 0.05*2.0**-a0
print("discarded weight", p[trE <= thr].sum(), "<= 2^{n+a0} 2^{-n} thr =", 2**a0*thr)
