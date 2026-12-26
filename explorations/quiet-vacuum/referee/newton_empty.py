"""A classical record that feels mass while EMPTY space stays exactly quiet.

One particle or none on a ring of n sites. Its density n_j is continuously
measured (rate gam at each site): the known collapse / Newtonian feedback set-up.
The record's drift is z_j = <n_j>. Newton-type feedback adds a phase; left out.
Basis: 0 = no particle, 1..n = particle at site j.
"""
import numpy as np
from scipy.linalg import expm
n, gam = 8, 0.3
H = np.zeros((n+1, n+1), complex)
for j in range(n):
    H[1+j, 1+j] = 2; H[1+j, 1+(j+1) % n] = H[1+(j+1) % n, 1+j] = -1
I = np.eye(n+1)
L = -1j*(np.kron(H, I) - np.kron(I, H.T))
for j in range(n):
    P = np.zeros((n+1, n+1)); P[1+j, 1+j] = 1
    L = L + gam*(np.kron(P, P) - .5*np.kron(P, I) - .5*np.kron(I, P))
ev = lambda r, t: (expm(L*t) @ r.reshape(-1)).reshape(n+1, n+1)
vac = np.zeros((n+1, n+1), complex); vac[0, 0] = 1
print("empty state after t=50: change %.1e" % abs(ev(vac, 50) - vac).max())
loc = np.zeros_like(vac); loc[3, 3] = 1
print("record drift, empty   :", np.round(np.diag(ev(vac, .3)).real[1:], 3))
print("record drift, particle:", np.round(np.diag(ev(loc, .3)).real[1:], 3))
q = lambda a: np.r_[0, np.exp(2j*np.pi*a*np.arange(n)/n)]/np.sqrt(n)
en = lambda a: 2 - 2*np.cos(2*np.pi*a/n)
r0 = np.outer(q(0), q(0).conj())
print("energy of a particle put in at rest, t=0,5,50:",
      [round(float(np.trace(H@ev(r0, t)).real), 3) for t in (0, 5, 50)])
# chi = c_q(t2) c_0^dag(t1) Omega: put a particle in, take it out with momentum q.
# <chi, U(tau) chi> by quantum regression gives the total energy of chi.
def G(tau, T, a):
    e0 = np.zeros(n+1); e0[0] = 1
    A = ev(np.outer(e0, q(0).conj()), tau)            # bra has particle, ket empty
    A = ev(np.outer(q(0), e0 @ A), T)                 # both have it; can hop k
    B = np.outer(A @ q(a), e0)                        # ket has particle, bra empty
    return np.vdot(q(a), ev(B, tau) @ e0)
t = np.linspace(0, 40, 801)
for a in (1, 4):
    g = np.array([G(s, 5., a) for s in t])
    w = np.linspace(-6, 6, 1201)
    # chi's energy distribution: (1/pi) Re int_0^inf exp(-iw tau) G dtau, as U = exp(iH tau)
    sp = np.array([np.trapezoid(np.exp(-1j*x*t)*g, t).real for x in w])/np.pi
    print("take out at q=%d: weight %.4f, energy peak %.2f (expected E_0-E_q = %.2f), share below zero %.2f"
          % (a, g[0].real, w[sp.argmax()], en(0)-en(a), sp[w < 0].sum()/sp.sum()))
