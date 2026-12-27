"""Independent non-perturbative check: one graviton mode, squeezed in Fock space, driven by the loop.
Coherence left = |<0|S^+ D(alpha) S|0>|, with alpha = g int_0^1 e^{iwt} dt.  No kernel is used."""
import numpy as np
from scipy.linalg import expm
N = 110; b = np.diag(np.sqrt(np.arange(1, N)), 1); bd = b.T
r = 0.6; vac = np.eye(N)[0]
worst = 0; top = 0
for f in (1.3, 1.5, 2.4):
    w = 2*np.pi*f; F = np.exp(1j*w/2)*np.sin(w/2)/(w/2)*1.5
    D = expm(1j*(F.conjugate()*b+F*bd))          # exp(i int J h), h = b e^{-iwt} + h.c.
    for ph in np.linspace(0, 2*np.pi, 13):
        # choose S so that S^+ b S = b cosh r - e^{i ph} b^+ sinh r, then u_sq = u cosh r - e^{-i ph} u* sinh r
        S = expm(0.5*r*(np.exp(-1j*ph)*b@b-np.exp(1j*ph)*bd@bd)); s = S@vac
        c = abs(s.conj()@D@s)
        pred = np.exp(-0.5*abs(F)**2*(np.cosh(2*r)-np.sinh(2*r)*np.cos(w-ph)))
        worst = max(worst, abs(c-pred)); top = max(top, c)
print('largest |Fock - formula|', worst, '; largest coherence over all angles', top, '(must be <= 1)')
