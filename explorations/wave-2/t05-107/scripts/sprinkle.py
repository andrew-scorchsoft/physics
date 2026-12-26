"""Decoherence from sprinkled jumps with a frame (kill test K2). NumPy only.

A jump at a, in the frame Lam, has the field S_mn * psi(x - a), where psi is a Gaussian of size L
in its own frame and S = Lam s Lam^T. A source b sees the amplitude f = integral of b^mn S_mn psi.
Everything is a derivative of a Gaussian, so f is exact. Coordinates are (t, x, y, z).
"""
import numpy as np

ETA = np.diag([-1.0, 1, 1, 1])
L = 1.0


def rotations(rng, n):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    w, x, y, z = q.T
    R = np.zeros((n, 4, 4))
    R[:, 0, 0] = 1
    R[:, 1, 1], R[:, 1, 2], R[:, 1, 3] = 1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)
    R[:, 2, 1], R[:, 2, 2], R[:, 2, 3] = 2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)
    R[:, 3, 1], R[:, 3, 2], R[:, 3, 3] = 2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)
    return R


def boosts(eta):
    eta = np.atleast_1d(eta)
    B = np.tile(np.eye(4), (len(eta), 1, 1))
    B[:, 0, 0] = B[:, 3, 3] = np.cosh(eta)
    B[:, 0, 3] = B[:, 3, 0] = np.sinh(eta)
    return B


def lorentz(rng, eta):
    n = len(np.atleast_1d(eta))
    return rotations(rng, n) @ boosts(eta) @ rotations(rng, n)


# One fixed, featureless symmetric jump tensor (lower indices), of unit size.
s0 = np.array([[0.4, 0.5, -0.2, 0.1], [0.5, -0.3, 0.6, 0.2], [-0.2, 0.6, 0.1, -0.4], [0.1, 0.2, -0.4, 0.7]])
s0 /= np.linalg.norm(s0)


class Source:
    """b^mn = P^mn(d) [ exp(-x.A^-1.x/2) cos(q.x) ], conserved and traceless."""

    def __init__(self, widths, q, order3=None, order2=None):
        self.A = np.diag(np.square(np.array(widths, float)))
        self.q = np.array(q, float)          # phase q_t t + q_x x + ...
        self.P3, self.P2 = order3, order2    # P[m, n, i, j, k] or P[m, n, i, j]

    def setup(self, Lam):
        M = L**2 * Lam @ np.swapaxes(Lam, 1, 2)
        C = self.A + M
        self_ = {"Ci": np.linalg.inv(C), "chol": np.linalg.cholesky(C)}
        li = np.linalg.inv(Lam)                      # lower-index tensors move with the inverse
        self_["S"] = np.swapaxes(li, 1, 2) @ s0 @ li
        detC = np.linalg.det(C)
        amp = (2*np.pi)**2 * np.sqrt(np.linalg.det(self.A) * L**8 / detC)
        H = self.A - self.A @ self_["Ci"] @ self.A   # (A^-1 + M^-1)^-1
        self_["amp"] = amp * np.exp(-0.5 * np.einsum("i,nij,j->n", self.q, H, self.q))
        self_["vol"] = np.sqrt(detC)
        self_["lin"] = np.einsum("nij,jk,k->ni", self_["Ci"], self.A, self.q)
        return self_

    def f(self, g, a):
        """a has shape (n, m, 4); returns the amplitude of a jump at a."""
        y = np.einsum("nij,nmj->nmi", g["Ci"], a)
        E = np.exp(-0.5*np.einsum("nmi,nmi->nm", y, a)) * g["amp"][:, None]
        phase = np.einsum("ni,nmi->nm", g["lin"], a)
        D = -y + 1j*g["lin"][:, None, :]
        Ci = g["Ci"]
        if self.P3 is not None:
            Q = np.einsum("nab,abijk->nijk", g["S"], self.P3)
            t = np.einsum("nijk,nmi,nmj,nmk->nm", Q, D, D, D, optimize=True)
            for sub in ("nijk,nij,nmk->nm", "nijk,nik,nmj->nm", "nijk,njk,nmi->nm"):
                t = t - np.einsum(sub, Q, Ci, D, optimize=True)
        else:
            Q = np.einsum("nab,abij->nij", g["S"], self.P2)
            t = np.einsum("nij,nmi,nmj->nm", Q, D, D, optimize=True) - np.einsum("nij,nij->n", Q, Ci)[:, None]
        return (t*np.exp(1j*phase)).real * E


def ring(tau=4.0, size=1.0, strength=1.0):
    """Spin-left minus spin-right ring, switched on and off: wave 1, after Corollary A1.
    b^0i = chi lap V_i, b^ij = -chi' (d_i V_j + d_j V_i), V = curl(z Phi)."""
    P = np.zeros((4, 4, 4, 4, 4))
    curl = {1: (2, 1.0), 2: (1, -1.0)}       # V_x = d_y Phi, V_y = -d_x Phi
    for i, (d, sg) in curl.items():
        for k in (1, 2, 3):
            P[0, i, k, k, d] += sg
            P[i, 0, k, k, d] += sg
        for j in (1, 2, 3):
            P[i, j, 0, j, d] -= sg
            P[j, i, 0, j, d] -= sg
    return Source((tau, size, size, size), np.zeros(4), order3=strength*P)


def weyl_wave(q, width, strength=1.0):
    """b^mn = d_a d_b W^{manb} exp(..) cos(q.x), with W a constant trace-free Weyl-type tensor."""
    e = np.array([[0, 0, 0, 0], [0, 1, 0.3, 0.2], [0, 0.3, -0.4, 0.5], [0, 0.2, 0.5, -0.6]])
    u = np.array([1.0, 0, 0, 0])
    h = ETA + np.outer(u, u)                 # upper indices throughout; e has zero trace
    g = np.zeros((4,)*4)
    X = 2*np.outer(u, u) + ETA
    for (a, b) in ((X, e), (e, X)):          # Kulkarni-Nomizu product, ordering W^{m a n b}
        g += np.einsum("mn,ab->manb", a, b) - np.einsum("mb,an->manb", a, b)
    P = np.einsum("manb->mnab", g)
    return Source((width,)*4, q, order2=strength*0.5*(P + np.swapaxes(P, 0, 1)))


def shell(src, eta, laws, rng, n=400, m=400, spread=1.6):
    """Rate per unit rapidity: 4 pi sinh^2(eta) x average over directions of the integral over a."""
    out = {k: [] for k in laws}
    g = src.setup(lorentz(rng, np.full(n, eta)))
    z = rng.normal(size=(n, m, 4))*spread
    w = np.exp(0.5*np.sum(z*z, -1)/spread**2)*(2*np.pi)**2*spread**4
    a = np.einsum("nij,nmj->nmi", g["chol"], z)
    f = src.f(g, a)
    for k, law in laws.items():
        per = g["vol"]*np.mean(law(f)*w, axis=1)*4*np.pi*np.sinh(eta)**2
        out[k] = (per.mean(), per.std()/np.sqrt(n))
    return out
