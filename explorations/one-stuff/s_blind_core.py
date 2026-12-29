"""One-quantum exchange amplitude -> (gamma, alpha1, alpha2).  Shared by the s_blind_* scripts.
L = 1/2 X^dag W X + Re(J^dag X) in Fourier space; two bodies with constant velocities and
k.v1 = k.v2 = omega give the cross term  L12 = -Re(J1^dag W^-1 J2).  With T = rho(1, v, vv):
k^2 L12/(4 pi G) = 1 + (g+1/2)(v1^2+v2^2) - (2g+2+a1/2) v1.v2 + (1+a2) (khat.v)^2 + O(v^4)."""
import numpy as np
SYM = []
for i in range(3):
    for j in range(i, 3):
        m = np.zeros((3, 3)); m[i, j] = m[j, i] = 1/np.sqrt(1 if i == j else 2); SYM.append(m)
ALL9 = [np.outer(a, b) for a in np.eye(3) for b in np.eye(3)]


def ppn(build, k=None, s=1e-3, seed=0, n=14):
    """build(k, omega) -> W, source(rho, P, T) -> J.  Returns S0, gamma, a1, a2, max fit residual."""
    r = np.random.default_rng(seed)
    k = r.normal(size=3) if k is None else np.asarray(k, float)
    k2 = k @ k; kh = k/np.sqrt(k2)

    def amp(v1, v2, w):
        W, src = build(k, w)
        J = [src(1+v@v/2, (1+v@v/2)*v, (1+v@v/2)*np.outer(v, v)) for v in (v1, v2)]
        d = np.sqrt(np.abs(W).max(axis=1)); d[d == 0] = 1
        X = np.linalg.lstsq(W/np.outer(d, d), J[1]/d, rcond=1e-13)[0]/d
        assert np.abs(W@X-J[1]).max() < 1e-7*np.abs(J[1]).max(), "source not in range: gauge clash"
        return -np.real(np.conj(J[0])@X)
    z = np.zeros(3)
    S0 = amp(z, z, 0.0)*k2
    A, b = [], []
    for _ in range(n):
        vl = r.normal(); v = [vl*kh + (lambda a: a-kh*(a@kh))(r.normal(size=3)) for _ in (0, 1)]
        y = (amp(s*v[0], s*v[1], s*vl*np.sqrt(k2))*k2/S0-1)/s**2
        A.append([v[0]@v[0]+v[1]@v[1], v[0]@v[1], vl**2]); b.append(y)
    A, b = np.array(A), np.array(b)
    c = np.linalg.lstsq(A, b, rcond=None)[0]
    g = c[0]-.5
    return S0, g, 2*(-c[1]-2*g-2), c[2]-1, np.abs(A@c-b).max()
