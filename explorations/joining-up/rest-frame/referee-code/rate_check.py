"""Referee's own check of the light spectral strength, the five-fold split, eq (2)-(3), the single cut-off numbers,
and the trade-off with extra friction.  Shares no code with rate.py or check.py.  About 10 s."""
import numpy as np
from scipy import integrate
rng = np.random.default_rng(11); eta = np.diag([-1., 1, 1, 1])
def boost(v):
    b2 = v@v; g = 1/np.sqrt(1-b2); L = np.eye(4); L[0, 0] = g; L[0, 1:] = L[1:, 0] = g*v
    L[1:, 1:] += (g-1)*np.outer(v, v)/b2; return L
# --- 1. covariant field strengths f = q e - e q; T_mn = sum over the two contractions, any gauge, any frame
def amp(q1, e1, q2, e2):
    f = lambda q, e: np.outer(q, e)-np.outer(e, q)
    a, b = f(q1, e1), f(q2, e2); X = a@eta@b.T
    return X+X.T-0.5*eta*np.sum((eta@a@eta)*b)
tots = []; split = np.zeros((5, 5))
B = [np.array(x)/np.sqrt(np.sum(np.array(x)**2)) for x in ([[1., 0, 0], [0, -1, 0], [0, 0, 0]], [[0, 1., 0], [1, 0, 0], [0, 0, 0]],
     [[0, 0, 1.], [0, 0, 0], [1, 0, 0]], [[0, 0, 0], [0, 0, 1.], [0, 1, 0]], [[1., 0, 0], [0, 1, 0], [0, 0, -2]])]
m = 1.7; NS = 20000
for t in range(NS):
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    q1, q2 = m/2*np.r_[1, n], m/2*np.r_[1, -n]
    a = np.cross(n, rng.normal(size=3)); a /= np.linalg.norm(a); b = np.cross(n, a)
    es = [np.r_[0, a], np.r_[0, b]]; s = 0
    lam = boost(rng.uniform(-.5, .5, 3)) if t < 500 else None
    for e1 in es:
        for e2 in es:
            T = amp(q1, e1, q2, e2)
            v = np.array([np.sum(T[1:, 1:]*x) for x in B]); split += np.outer(v, v)/NS; s += v@v
            if lam is not None:      # boosted, with a random gauge shift of the polarisations
                g1, g2 = rng.normal(size=2); Tb = amp(lam@q1, lam@(e1+g1*q1), lam@q2, lam@(e2+g2*q2))
                P = lam@(q1+q2)
                assert abs(np.sum((eta@Tb@eta)*Tb)-v@v) < 1e-8 and np.abs(eta@P@Tb).max() < 1e-8 and abs(np.trace(eta@Tb)) < 1e-8
    tots.append(s)
print("sum |T|^2/m^4 =", np.mean(tots)/m**4, "-> strength x 8 pi/m^4 =", np.mean(tots)/m**4/2)
print("split over five directions x5/total:\n", np.round(split*5/np.mean(tots), 2))
# --- 2. cross-check by a conformal scalar, whose <TT> is 1/12 of light's (free-field C_T = 4/3 : 16)
q = rng.normal(size=(100000, 3)); q *= (m/2/np.linalg.norm(q, axis=1))[:, None]
Tij = 2*q[:, :, None]*q[:, None, :]; Tij -= np.trace(Tij, axis1=1, axis2=2)[:, None, None]*np.eye(3)/3
print("light/scalar ratio:", np.mean(tots)/np.mean(np.sum(Tij**2, (1, 2))), "(expect 12)")
# --- 3. integrals, with s = w^2-k^2 as variable
mu, Lam = 1e-3, 1.
I = integrate.dblquad(lambda s, k: 4*np.pi*k*k*s/(2*np.sqrt(k*k+s)), 0, Lam, 0, mu*mu, epsabs=1e-24)[0]/(2*np.pi)**4
print("eq (3): direct/closed form =", I/(mu**4*Lam**2/(32*np.pi**3)))
f = lambda p: integrate.dblquad(lambda k, w: 4*np.pi*k*k*(w*w-k*k)*w**p, 0, 1, 0, lambda w: w)[0]/(2*np.pi)**4
print("single cut-off: pairs %.4e, energy %.4e; Newton only 1/(2100 pi^3) = %.4e" % (f(0), f(1), 1/(2100*np.pi**3)))
# --- 4. trade-off with arbitrary extra forces and friction g.  Complete positivity given the record means
#     D - chi^+ M^-1 chi/4 -+ Im g >= 0.  Then what the vacuum absorbs is K = M + D - Im chi - Im g.
herm = lambda A: (A+A.conj().T)/2
worst = np.inf
for _ in range(20000):
    n = 5; c = lambda: rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    A = c()*np.exp(rng.normal(size=n)*1.5); M = herm(A@A.conj().T)+1e-6*np.eye(n); chi = c(); Ig = herm(c())*np.exp(rng.normal())
    w, U = np.linalg.eigh(Ig); absg = (U*abs(w))@U.conj().T
    D0 = herm(chi.conj().T@np.linalg.solve(M, chi))/4+absg
    K = M+D0-(chi-chi.conj().T)/2j-Ig
    v = rng.normal(size=n)+1j*rng.normal(size=n); z = v.conj()@chi@v
    worst = min(worst, ((v.conj()@K@v).real-(abs(z)-z.imag))/(abs(z)))
print("smallest (K - (|chi| - Im chi))/|chi| with friction added, 20,000 tries: %.2e (must be >= 0)" % worst)
