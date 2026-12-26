"""A cold medium at rest: a classical record that follows matter while the vacuum gives out nothing.

Phi = field that pushes matter, h = classical record.  In one frame, at every wavenumber k take
   chi(w,k) = 4 pi G / (k^2 - w^2 + g (-i w)^s),   0<s<1,  c = 1     (the pull, sign dropped)
and Gaussian vacuum correlations for w>0 (the medium takes energy hbar w)
   S>  = [[S_hh, i hbar chi], [c.c., 2 hbar Im chi]],    S< = [[S_hh, 0],[0, 0]]
Checks: both matrices are positive; [h,h]=0; the commutators are retarded with speed <= c;
chi -> Newton at w=0; emission S<_PhiPhi = 0.
"""
import numpy as np
from scipy.integrate import quad
G, hb, s, g = 1., 1., 0.5, 0.05
lam = lambda z: z*z + g*z**s                          # z = -i w
chi = lambda w, k: 4*np.pi*G/(k*k + lam(-1j*w + 1e-14))
worst = np.inf; ratio = []
for k in np.geomspace(.01, 100, 41):
    for w in np.geomspace(1e-6, 1e3, 181):
        x = chi(w, k); im = x.imag
        assert im > 0
        Shh = hb*abs(x)**2/(2*im)*(1+1e-9)            # least record noise
        M = np.array([[Shh, 1j*hb*x], [np.conj(1j*hb*x), 2*hb*im]])
        ev = np.linalg.eigvalsh(M/np.trace(M).real); worst = min(worst, ev[0])
        ratio.append(Shh*w**s)
print("smallest eigenvalue / trace of S>:", worst, "(zero up to rounding means pure)")
print("record noise x w^s, min and max over all k:", min(ratio), max(ratio),
      " expected 2 pi G hbar/(g sin(pi s/2)) =", 2*np.pi*G*hb/(g*np.sin(np.pi*s/2)))
# causality: in space the response to a pulse is Laplace^-1 of exp(-r sqrt(lam(z)))/r.
# exp(-r(sqrt(lam)-z)) is bounded and analytic for Re z>0, so nothing arrives before t=r.
z = np.concatenate([a+1j*np.linspace(-200, 200, 4001) for a in (1e-3, .1, 1, 10, 100)])
print("min Re(sqrt(lam(z)) - z) in the right half plane:", (np.sqrt(lam(z))-z).real.min(), "(must be >= 0)")
def resp(t, r, z0=2.0):
    """field at (t,r) from a smooth source t e^{-t}: numerical inverse Laplace"""
    f = lambda y: (np.exp((z0+1j*y)*t - r*np.sqrt(lam(z0+1j*y)))/(1+z0+1j*y)**4).real
    ys = np.linspace(0, 4000, 800001); v = f(ys); return np.sum((v[1:]+v[:-1])/2)*(ys[1]-ys[0])/np.pi/r
print("field at r=5:", {t: float(f"{resp(t,5.):.3e}") for t in (3., 4.9, 6., 8., 12.)}, "(zero before t=5)")
print("static limit chi*k^2/(4 pi G) at k=1:", [round(abs(chi(w, 1.))/(4*np.pi), 5) for w in (1e-2, 1e-4, 1e-8)])
# Kramers-Kronig: the static pull is made by the absorption alone
k = 1.; val = quad(lambda u: chi(np.exp(u), k).imag, -40, 0, limit=400)[0] \
            + quad(lambda u: chi(np.exp(u), k).imag, 0, 15, limit=2000, points=[0.05])[0]
print("(2/pi) int Im chi dw/w divided by Newton:", 2/np.pi*val/(4*np.pi))
# full-interval positivity in a boosted frame fails: energy is only positive in the rest frame
print("a mover at speed v meets w' = gamma(w - v k) < 0 whenever w < v k: that is drag, and why the cone is needed")
