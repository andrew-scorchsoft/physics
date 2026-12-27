"""Referee's code. Shares nothing with ../scripts.
Inequalities (3), (4), (5) with TWO weighted pairs of modes (S = sigma_1 + sigma_2) and random states, plus a gradient search.
Then: the sharp power in Theorem 2, and the spread of the glow (mean square), in the model with d = gamma^-a."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(77); L = 3
a = np.diag(np.sqrt(np.arange(1., L)), 1); I = np.eye(L)
def on(x, i): 
    o = np.eye(1)
    for j in range(4): o = np.kron(o, x if j == i else I)
    return o
A = [on(a, i) for i in range(4)]; sg = np.array([1., .35]); S = sg.sum()
X = sg[0]*A[0]@A[1] + sg[1]*A[2]@A[3]; Nn = np.diag(sum(w*(A[2*l].T@A[2*l] + A[2*l+1].T@A[2*l+1]) for l, w in enumerate(sg)))
dim = L**4; one = L + 1                                # the state |0 0 1 1>
def parts(z, J, D):
    z = z.reshape(J, -1); k = (z[:, :D*D] + 1j*z[:, D*D:2*D*D]).reshape(J, D, D)
    v = z[:, 2*D*D:2*D*D+dim] + 1j*z[:, 2*D*D+dim:]; return k, v/np.linalg.norm(v, axis=1)[:, None]
def test(z, J, D=3):
    k, v = parts(z, J, D); k0 = k[:, :, 0]; kx = k[:, :, 1]; c = k[:, 0, 0]
    de = k0.copy(); de[:, 0] -= c; ep = kx.copy(); ep[:, 1] -= c
    n = (abs(v)**2@Nn); x = np.einsum('ja,ab,jb->j', v.conj(), X, v); ov = (k0.conj()*kx).sum(1); sq = lambda q: (abs(q)**2).sum(1)
    nu, H, G, g = (sq(k0)*n).sum(), (sq(kx)*n).sum(), sq(ep).sum(), (abs(de[:, 1])**2).sum()
    y1 = abs((ov*v[:, 0].conj()*v[:, one]).sum()); w = (sq(k0)*abs(v[:, one])**2).sum()
    return abs((ov*x).sum())/(2*np.sqrt(nu*(2*H + 2*nu + S*G)) + nu/2 + np.sqrt(S*nu*g)), y1/(np.sqrt(w)*(2*np.sqrt(G) + np.sqrt(g)))
def rand(J, D=3):
    z = rng.normal(size=(J, 2*D*D + 2*dim)); z[:, 2*D*D:] *= 10**rng.uniform(-3, 0); z[:, 2*D*D] += 1; z[:, :2*D*D] *= 10**rng.uniform(-1.5, .5, size=(J, 2*D*D)); return z.ravel()
best = np.zeros(2)
for _ in range(6000): J = rng.integers(1, 5); best = np.maximum(best, test(rand(J), J))
print("(3), (4): largest left/right, random:", best.round(3))
for i in (0, 1): print(f"   gradient search on ({3+i}):", round(max(-minimize(lambda z: -test(z, 1)[i], rand(1), method='L-BFGS-B', options=dict(maxiter=60, maxfun=9000)).fun for _ in range(4)), 3))
b = 0
for _ in range(4000):                                                    # (5): vacuum entangled between left (kicks) and right (chi')
    D, J = 4, rng.integers(1, 4); psi = rng.normal(size=(D, D)) + 1j*rng.normal(size=(D, D)); psi *= np.exp(-rng.uniform(0, 2)*np.arange(D)); psi /= np.linalg.norm(psi)
    k, v = parts(rand(J, D), J, D); R = rng.normal(size=(D, D)) + 1j*rng.normal(size=(D, D)); R -= np.vdot(psi, psi@R.T)*np.eye(D)
    y = nu = g = 0
    for kj, vj in zip(k, v):
        ph = kj@psi; n = abs(vj)**2@Nn; y += np.vdot(ph, ph@R.T)*(vj.conj()@X@vj); nu += np.linalg.norm(ph)**2*n; g += np.linalg.norm(ph - np.vdot(psi, ph)*psi)**2
    b = max(b, abs(y)/(np.linalg.norm(R, 2)*(2*nu + 3*np.sqrt(S*nu*g))))
print("(5): largest left/right:", round(b, 3))
print("Flash model, sums over frames up to boost 10, 100, 1000, 10000 (du = sinh^2 deta dOmega):")
eta = np.linspace(0, np.arccosh(1e4), 200001); G = np.cosh(eta); mu = 4*np.pi*np.sinh(eta)**2*(eta[1] - eta[0])
at = [np.searchsorted(G, x*.9999) for x in (10, 100, 1000, 10000)]
for a_ in (1.8, 2.2, 3.2, 4):
    d = G**-a_; f = lambda x: "  ".join(f"{q:9.3g}" for q in np.cumsum(mu*x)[at])
    print(f"   a = {a_}: number {f(d)} | energy {f(d*G)} | mean SQUARE of number, rate d^2 x (1/d)^2 {f(d*d/d**2)}")
