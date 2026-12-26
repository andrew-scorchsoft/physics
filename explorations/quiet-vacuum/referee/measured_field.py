"""The plain way to write a scalar field into a classical record, done exactly.

A free massive field on a ring starts in its true vacuum. At every step each site
is copied, weakly, onto a fresh pointer. The pointer reading z is the record.
Everything is linear, so each operator is a row of numbers over the starting ones.
"""
import numpy as np
n, T, dt, m, kap = 12, 80, 0.2, 1.0, 0.25
D = n + n*T                                   # field modes, then pointer modes
C = 2*np.eye(n) - np.roll(np.eye(n), 1, 0) - np.roll(np.eye(n), -1, 0) + m**2*np.eye(n)
w2, V = np.linalg.eigh(C); w = np.sqrt(w2)
f = lambda h: V @ np.diag(h) @ V.T
c, s_w, ws = f(np.cos(w*dt)), f(np.sin(w*dt)/w), f(w*np.sin(w*dt))
cov = np.zeros(2*D) + .5                      # pointers: least-noise states
Q = np.zeros((n, 2*D)); P = np.zeros((n, 2*D))
Q[:, :n] = np.eye(n); P[:, D:D+n] = np.eye(n)
S = np.diag(cov); S[:n, :n] = f(1/(2*w)); S[D:D+n, D:D+n] = f(w/2)
comm = lambda a, b: a[:, :D] @ b[:, D:].T - a[:, D:] @ b[:, :D].T      # [a,b]/i
en = lambda: .5*np.trace(P@S@P.T) + .5*np.trace(C@Q@S@Q.T)
z, phi, e = [], [], [en()]
for t in range(T):
    Q, P = c@Q + s_w@P, c@P - ws@Q
    a = np.arange(n); X = np.zeros((n, 2*D)); X[a, n+n*t+a] = 1
    Y = np.zeros((n, 2*D)); Y[a, D+n+n*t+a] = 1
    z.append(Q + X/kap); P = P - kap*Y; phi.append(Q); e.append(en())
Z = np.array(z); F = np.array(phi)
zz = max(abs(comm(Z[a], Z[b])).max() for a in range(0, T, 5) for b in range(0, T, 5))
late = max(abs(comm(Z[a], F[b])).max() for a in range(0, T, 5) for b in range(a, T, 5))
early = max(abs(comm(Z[a], F[b])).max() for a in range(0, T, 5) for b in range(0, a, 5))
print("[z,z] %.1e   [z, later matter] %.1e   [z, earlier matter] %.2f" % (zz, late, early))
print("vacuum energy put in per step per site: %.5f   kappa^2/4 = %.5f" % ((e[-1]-e[0])/T/n, kap**2/4))
