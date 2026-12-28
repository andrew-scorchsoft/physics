# Reverse direction, limit model: sector values S(theta, sigma) for Alice f = sign cos (same period both axes),
# Bob optimal in each sector; joint control (l=1) vs two halves under the sign-flip (PPT) relaxation.
import numpy as np, sys
from math import pi, sqrt
from scipy.special import erf
def fsm(x, s):
    x = np.mod(x, 2*pi)
    if s < 1e-12: return np.where(np.cos(x) >= 0, 1.0, -1.0)
    out = -np.ones_like(x)
    for m in range(-6, 7):
        c0 = 2*pi*m; out += erf((x - c0 + pi/2)/(s*sqrt(2))) - erf((x - c0 - pi/2)/(s*sqrt(2)))
    return out
q = 199; j = np.arange(q)
F = np.exp(2j*pi*np.outer(j, j)/q)/sqrt(q)      # columns: eigenvectors of the shift
sig = np.linspace(0, 2.0, 41)
ms = np.arange(0, q//2 + 1)
Stab = np.zeros((len(ms), len(sig)))
rng = np.random.default_rng(3)
offs = rng.random((2, 2))*2*pi
for a, m in enumerate(ms):
    # V = S^m ; its eigenvectors are the Fourier vectors with eigenphase -2 pi k m / q
    zph = np.mod(-2*pi*j*m/q, 2*pi)
    for b, s in enumerate(sig):
        v = 0
        for o1, o2 in offs:
            gx = fsm(2*pi*j/q + o1, s); gz = (F*fsm(zph + o2, s))@F.conj().T
            M1 = np.diag(gx) + gz; M2 = np.diag(gx) - gz
            v += (np.abs(np.linalg.eigvalsh(M1)).sum() + np.abs(np.linalg.eigvalsh(M2)).sum())/q
        Stab[a, b] = v/len(offs)
xx = np.linspace(0, 2*pi, 2001)[:-1]
for b, s_ in enumerate(sig):
    g = np.abs(fsm(xx, s_)); Stab[0, b] = 2*np.maximum(g[:, None], g[None, :]).mean()
np.savez('stab.npz', th=2*pi*ms/q, sig=sig, S=Stab)
print("theta=0 row (must be <=2):", np.round(Stab[0, ::8], 4))
print("max over table:", Stab.max())
