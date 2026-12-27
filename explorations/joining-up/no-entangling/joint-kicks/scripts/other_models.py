"""How the known models sit with |r|^2 <= glow x (1 + heat). One packet of each species, as an oscillator.

A Gaussian channel from 2 to 1 has b_1 -> c b_2 + noise.  Glow nu = <n_1> from the vacuum.
Quantum mechanics alone needs nu >= max(0, |c|^2 - 1).  Can't entangle (helper beside 2) needs nu >= |c|^2.
"""
import numpy as np
from scipy.linalg import expm

print("1. Section 5.2 of the parent proof, kept exactly: drag D = c w^5 on both species, pull F = 1/s, noise G = sqrt(D^2+F^2)-D")
print("   w = energy of a boosted pair packet at s = 5, one packet long (time 1 in its own frame, boost in ours)")
F, c = .2, .01
print("     boost     drag       response r    glow nu     r^2      nu >= r^2")
for g in (1, 1.5, 2, 3, 5, 10):
    w = g*np.sqrt(5); D = c*w**5; G = np.sqrt(D*D+F*F)-D; t = 1.*g
    # d b_1/dt = -D b_1 - iF b_2 (and 1<->2), number: dn/dt from moments M = <b_i^+ b_j>
    A = np.array([[-D, -1j*F], [-1j*F, -D]])
    U = expm(A*t); r = abs(U[0, 1])
    ts = np.linspace(0, t, 4001); Us = np.array([expm(A*x)[0] for x in ts[::20]])
    nu = np.trapezoid(2*G*(abs(Us)**2).sum(1), ts[::20])
    print(f"   {g:6.1f}  {D:10.3f}   {r:.3e}   {nu:.3e}   {r*r:.3e}   {nu >= r*r}")
print("   The pull is the same at every boost. The exact response isn't: the drag kills it.")

print("\n2. Weak coupling and long times: average glow rate over the first 1/(2D), two-way pull, against r^2/t (one-way pull: r^2/t = F^2/(2eD))")
for D in (.05, .2, 1.):
    F = .1; G = np.sqrt(D*D+F*F)-D; A = np.array([[-D, -1j*F], [-1j*F, -D]]); t = 1/(2*D)
    ts = np.linspace(0, t, 400); nu = np.trapezoid([2*G*(abs(expm(A*x)[0])**2).sum() for x in ts], ts)
    r = abs(expm(A*t)[0, 1]); print(f"   D={D:.2f}: glow rate {nu/t:.5f} >= r^2/t {r*r/t:.5f}   (one-way: {F*F/(2*np.e*D):.5f})")

print("\n3. Flashes on slow matter: species 2 in {no particle, particle left, particle right}, species 1 in {none, L, R}")
# flash: measure 2's number density with blur, then push 1 by a phase that depends on the outcome
Ks = []
for y in (0, 1):
    M = np.sqrt(np.diag([.5*0, .8 if y == 0 else .2, .8 if y == 1 else .2]))
    H = np.diag([0, 0., 1.]) if y == 0 else np.diag([0, 1., 0.])   # force towards the flash
    Ks.append(np.kron(expm(-.7j*H), M))
Ks.append(np.kron(np.eye(3), np.diag([1., 0, 0])))
assert np.allclose(sum(K.conj().T@K for K in Ks), np.eye(9))
def Phi(X, s1):                                                  # <s1| Phi*(X x 1) |s1>
    Z = sum(K.conj().T@np.kron(X, np.eye(3))@K for K in Ks).reshape(3, 3, 3, 3)
    return np.einsum('i,iajb,j->ab', s1.conj(), Z, s1)
vac = np.array([1, 0, 0.]); sup = np.array([0, 1, 1])/np.sqrt(2)
mom = np.zeros((3, 3), complex); mom[1, 2], mom[2, 1] = -1j, 1j   # current between L and R
print("   push on 1 when 2 is left, right:", np.round(np.diag(Phi(mom, sup)).real[1:], 4), "(a real pull)")
worst = 0
for i in range(3):
    for j in range(3):
        X = np.zeros((3, 3)); X[i, j] = 1; E = Phi(X, vac)
        worst = max(worst, abs(E - X[0, 0]*np.eye(3)).max())
print(f"   response of 1's empty state to 2, any observable: {worst:.1e}; so r = 0, glow = 0, and the inequality says 0 <= 0")
