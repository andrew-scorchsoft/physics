"""An explicit law for the second theorem: pull relativistic at every boost, drag with a frame.
 pull   F_12 = F_21 = (8 pi G/p^2) g1(p^2)
 drag   chi = 8 pi G (k^2/Es^2)^2 / (Q (kap+Q)),  Q = sqrt(p^2):   Im chi = (8 pi G/s) Dh,  Dh = (k/Es)^4 kap sqrt(s)/(s+kap^2) for s > 0, zero for spacelike p
 noise  G_i = the least that (2) of no-entangling/PROOF.md allows with n = Im F_12:  A G >= |F|^2, A >= 2|Im F|, A = G + 2D.
Causal: four space derivatives of a relativistic retarded kernel.  Prints the largest Es the sky allows, then what showers say."""
import numpy as np
import glow_limit as gl
from law import step
def make_j(kap, Es):
    x = np.geomspace(1e-7, 1e7, 1200)                       # s/kap^2
    g = step(1/(1-1j*np.sqrt(x)), 6, 3)
    def j(E):
        w = E+np.geomspace(1e-5, 1e5, 400)*(E+Es); out = np.empty(len(w))
        for i, W in enumerate(w):
            s = x*kap**2; k = np.sqrt(np.maximum(W*W-s, 0)); D = (k/Es)**4*np.sqrt(x)/(x+1)-g.imag    # own pull adds Im F = -Im g
            G = np.maximum(np.sqrt(D*D+abs(g)**2)-D, 2*abs(g.imag)-2*D); m = s < 4*E*(W-E)
            out[i] = np.trapezoid((s*G)[m], s[m]) if m.sum() > 1 else 0
        return gl.G/(4*np.pi**3)*np.trapezoid(out, w)
    return j
def limit(kap):
    lo, hi = 0., 7.
    for _ in range(14):
        m = (lo+hi)/2; j = make_j(kap, 10**m); E = np.geomspace(10**m*1e-2, 10**m*30, 16)
        r = max(gl.flux(j, e)/gl.budget(e) for e in E); lo, hi = (m, hi) if r < 1 else (lo, m)
    return 10**lo
B = lambda E: 4*gl.G/np.pi*(5e8)**2*(np.log(2*9.4e8*E/2.5e17)+1)
for L in (40e-6, 10e-6):
    Es = limit(gl.hbc/L); print(f"1/kap = {L*1e6:.0f} um: Es <= {Es:.1e} eV.  Quanta per collision, N_s B with N_s = (k/Es)^4: " + ", ".join(f"{k:.0e} eV: {(k/Es)**4*B(k):.0e}" for k in (1e13, 1e15, 1e17, 1e19, 1e20)), flush=True)
