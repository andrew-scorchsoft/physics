"""Referee checks for A-REFEREE.md. Independent of a_thm_*.py except check 4, which reuses the model builder."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import contextlib, io
import numpy as np
from scipy.linalg import expm

# 1. Section 2 inequality with ordinary number-conserving matter: two coaxial 4-site rings,
#    two identical particles, hopping on and between the rings, repulsion V on the same site.
def two_body(stat, g, V, t):
    P = np.roll(np.eye(4), 1, 0); ring = -(P + P.T); X = np.array([[0, 1], [1, 0]])
    h = np.kron(np.eye(2), ring) - g*np.kron(X, np.eye(4)); I = np.eye(8)
    H = np.kron(h, I) + np.kron(I, h) + V*np.diag([float(i == j) for i in range(8) for j in range(8)])
    U = expm(-t*H)
    def Z(m1, m2):
        w = lambda s, m: np.kron(np.eye(2)[s], 1j**(m*np.arange(4)))/2
        a, b = w(0, m1), w(1, m2); v = (np.kron(a, b) + stat*np.kron(b, a))/np.sqrt(2)
        return (v.conj()@U@v).real
    return np.log(Z(1, 1)/Z(1, -1))
print("1. ln(Z_par/Z_anti); theorem would need <= 0")
for V in (0., 3.):
    print("   V=%g bosons %.4f, fermions %.4f" % (V, two_body(1, .3, V, 1.), two_body(-1, .3, V, 1.)))
print("   free-boson formula ln(1+tanh^2) = %.4f" % np.log(1+np.tanh(.3)**2))

# 2. Cross-plane couplings written as -sum M_ab O_a (R K O_b K): reflection positive with K alone needs M >= 0.
#    basis O = (b, b^dag), real matrices, so K does nothing to them.
hop, pair = np.array([[0, 1.], [1, 0]]), np.eye(2)
print("2. eigenvalues of M: hopping", np.linalg.eigvalsh(hop), " hopping+pairing", np.linalg.eigvalsh(hop+pair))

# 3. K-odd tangential h on a periodic chain normal to the mirror. Static response of 0.5*k_perp^2 h^2 + 0.5*sign*(...)^2
N = 64; kz = 2*np.pi*np.arange(N)/N; kp2 = 0.05
for name, s in (("uniform stiffness (h-h')^2", 1), ("mirror-allowed stiffness (h+h')^2", -1)):
    chi = np.fft.ifft(1/(kp2 + 2 - 2*s*np.cos(kz))).real
    print("3. %s: chi(z=1..4) =" % name, np.round(chi[1:5], 3), "| K-only mirror positivity needs all <= 0")

# 4. Einstein-aether: does the scalar wave match too, with b fixed by the kinetic term (no fitting)?
with contextlib.redirect_stdout(io.StringIO()):
    import a_thm_constraint as M
rng = np.random.default_rng(1); worst = 0; n = 0
while n < 100:
    c1, c2, c3, c4 = rng.uniform(-.6, .9, 4); c13, c14 = c1+c3, c1+c4; D = 2*c1-c1**2+c3**2; den = 2+c13+3*c2
    if not (c13 < 1 and .05 < c14 < 1.95 and D > .02 and (c13+c2)/den > .02): continue
    a = 1/(1-c13); q = .25; e = 2*q/c14; f = (a*a*D-a*a)/a; b = (1+c2)/den
    k = rng.normal(size=3); H, G, k2 = M.build(k, a, b, 1., 1., e, f)
    w2 = np.sort((np.linalg.eigvals(M.omega()@H)/1j).real**2)/k2
    cS = (c13+c2)*(2-c14)/(c14*(1-c13)*den); worst = max(worst, np.sort(abs(w2-cS))[1]/cS); n += 1
print("4. scalar speed, 100 random aether points: worst relative mismatch %.1e" % worst)

# 5. Commuting energy and momentum labels that do move. Ring of L sites; mover i has momentum label p_i,
#    energy label |p_i|. Link x joins x and x+1. Gauss laws: rho - dE = 0 and p + 2 d(pi) = 0.
#    A hop across a link shifts E by -|p| and pi by +p/2 there: the particle's hop is dressed, its charge is not.
L = 5; rng = np.random.default_rng(3); worst = 0
def gauss(x, p, E, pi):
    r = np.zeros(L); J = np.zeros(L); np.add.at(r, x, abs(p)); np.add.at(J, x, p)
    return np.concatenate([r - (E - np.roll(E, 1)), J + 2*(pi - np.roll(pi, 1))])
for trial in range(300):
    x = rng.integers(0, L, 3); p = rng.choice([-2, -1, 1, 2], 3).astype(float)
    E = rng.integers(-3, 4, L).astype(float); pi = rng.integers(-3, 4, L)/2; g0 = gauss(x, p, E, pi)
    for _ in range(20):
        i, d = rng.integers(3), rng.choice([-1, 1]); a = x[i]; x[i] = (a + d) % L; link = a if d > 0 else x[i]
        E[link] -= d*abs(p[i]); pi[link] += d*p[i]/2
    worst = max(worst, abs(gauss(x, p, E, pi) - g0).max())
print("5. commuting labels: largest change of any local constraint after 20 dressed hops: %.1e" % worst)

# 6. Coaxial current rings, source term -J.A with an ordinary photon: energy -M I I', M = mutual inductance (Neumann).
t = 2*np.pi*(np.arange(400)+.5)/400
M12 = lambda z: np.mean(np.cos(t)/np.sqrt(2 - 2*np.cos(t) + z*z))
print("6. mutual inductance at z=1,3,10 (positive: parallel currents attract):", [float("%.2e" % M12(z)) for z in (1, 3, 10)])
