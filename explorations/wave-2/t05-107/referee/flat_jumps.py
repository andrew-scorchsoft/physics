"""Referee's own test of claim 2 for jumps on lines, sheets and walls (the author's code only does points).

Works in momentum space. A jump of type 'line/sheet/wall' has a transform living on a plane D' through 0 in its
own frame. Move it by Lam. The source has compactly supported momenta (a bump), so nothing leaks.
f(a) = (1/g) * integral over D of S.bhat(c) psihat exp(i c.a) dc,  count = g * integral da * law(f),
g = stretch of the plane by Lam. Shell rate = 4 pi sinh^2(eta) * mean over rotations.
Growth in eta means infinite decoherence. Signature (-,+,+,+).
"""
import sys
import numpy as np
ETA = np.diag([-1., 1, 1, 1])
rng = np.random.default_rng(7)

def rot(n):
    M = np.zeros((n, 4, 4)); M[:, 0, 0] = 1
    for k in range(n):
        q, r = np.linalg.qr(rng.normal(size=(3, 3))); q = q*np.sign(np.diag(r))
        if np.linalg.det(q) < 0: q[:, 0] *= -1
        M[k, 1:, 1:] = q
    return M

A = rng.normal(size=(4, 4)); A = A + A.T
s = rng.normal(size=(4, 4)); s = s + s.T; s /= np.linalg.norm(s)
RAD = 0.6

def bhat(p, p0, traceless=True):
    """projected tensor times a bump, p has shape (..., 4) upper indices"""
    pl = p @ ETA; p2 = np.sum(pl*p, -1)
    r2 = np.sum((p - p0)**2, -1)/RAD**2
    w = np.where(r2 < 1, np.exp(1 - 1/np.maximum(1 - r2, 1e-9)), 0)
    p2 = np.where(w > 0, p2, 1.0)
    Pi = ETA - p[..., :, None]*p[..., None, :]/p2[..., None, None]
    X = Pi @ ETA @ A @ ETA @ Pi
    tr = np.einsum('...ab,ab->...', X, ETA)
    return (X - Pi*tr[..., None, None]/3)*w[..., None, None]

def shell(dim, eta, p0, n, jump, N=32, W=1.3):
    """dim = dimension of D: 3 line, 2 sheet, 1 wall."""
    B = np.eye(4); B[0, 0] = B[1, 1] = np.cosh(eta); B[0, 1] = B[1, 0] = np.sinh(eta)
    Dp = np.eye(4)[:, 4-dim:]
    tot = np.zeros((n, 3))
    pn = np.linalg.norm(p0)
    R1, R2 = rot(n), rot(n)
    ax = (np.arange(N) - N//2)*(2*W*RAD/N); dc = ax[1] - ax[0]
    G = np.stack(np.meshgrid(*[ax]*dim, indexing='ij'), -1)
    for k in range(n):
        Lam = R1[k] @ B @ R2[k]
        M = Lam @ Dp; Q, R = np.linalg.qr(M); g = abs(np.linalg.det(R))
        c0 = Q.T @ p0
        if np.linalg.norm(p0 - Q @ c0) >= RAD: continue
        p = (G + c0) @ Q.T
        Li = np.linalg.inv(Lam)
        S = Li.T @ jump @ Li
        F = np.einsum('...ab,ab->...', bhat(p, p0), S)*np.exp(-0.5*np.sum((p @ Li.T)**2, -1))
        pad = 2*N
        f = np.fft.fftn(F, s=(pad,)*dim)*dc**dim/g
        da = (2*np.pi/(pad*dc))**dim
        # real source: f = Re(f e^{i phase}); the fast carrier phase is averaged over 8 values
        ph = np.arange(8)*2*np.pi/8 + 0.1
        fr = f[..., None]*np.exp(1j*ph); fr = 30*fr.real
        for j, law in enumerate((lambda u: 1 - np.cos(u), np.abs, lambda u: np.abs(u)**0.2)):
            tot[k, j] = g*da*np.sum(law(fr))/8
    w = 4*np.pi*np.sinh(eta)**2
    return w*tot.mean(0), w*tot.std(0)/np.sqrt(n)

sp0, tm0 = np.array([0, 0, 0, 2.]), np.array([2., 0, 0, 0])
for dim, name, n in ((3, 'line', 400), (2, 'sheet', 4000), (1, 'wall', 60000)):
    print(name)
    prev = None
    for eta in (1, 2, 3, 4, 5, 6):
        r, e = shell(dim, eta, sp0, n, s)
        print('  spacelike', eta, '  '.join('%.3g+-%.1g' % q for q in zip(r, e)),
              '' if prev is None else ' slopes ' + ' '.join('%.2f' % v for v in np.log(r/prev)), flush=True)
        prev = r
    r, _ = shell(dim, 3, sp0, n//4, ETA); print('  trace-only jump', r.max() if r.max() < 1e-6 else r)
