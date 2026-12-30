#!/usr/bin/env python3
"""D263 route D. Vacuum-energy and 1/G sum rules at one loop. Weights per field (units of 6 k1, fermion sign in):
minimal real scalar +1, conformal scalar 0, Weyl +1, massless vector -4, massive vector -3.  Seconds."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import least_squares
from math import pi, sqrt
MP = 1.22089e19
# --- 1. weights from the energy spectrum on a unit three-sphere, cutoff on energy: E = half sum d w f(w) ---
# linear-in-curvature part = coefficient of Lambda^2 after removing Lambda^4; vector fixes the unit (-4).
n = np.arange(1, 40000, dtype=float)
def quad(ws, ds, sign):
    L = np.array([200., 300., 400., 500.]); E = [sum(.5*sign*np.sum(d*w*np.exp(-(w/l)**2)) for w, d in zip(ws, ds)) for l in L]
    return np.polyfit(L**2, np.array(E)/L**2, 1)[1]
u = quad([n], [2*(n*n-1)], 1)/-4                      # photon: w=n, degeneracy 2(n^2-1)
h = n-.5
W = {"minimal scalar": quad([np.sqrt(n*n-1)], [n*n], 1)/u, "conformal scalar": quad([n], [n*n], 1)/u,
     "Weyl fermion": quad([h], [2*(h*h-.25)], -1)/u, "dimension-zero scalar": quad([n-1, n+1], [n*n, n*n], 1)/u}
print("1. weights, energy cutoff on S^3:", {k: round(float(v), 3) for k, v in W.items()}, "(vector -4)")
def heat(lams, d):                                     # covariant cutoff on S^4, R=12: heat trace -> 6 k1
    s = np.linspace(.004, .02, 12); y = [16*pi**2*x*x/(8*pi**2/3)*sum(np.sum(d*np.exp(-x*l)) for l in lams) for x in s]
    return np.polynomial.polynomial.polyfit(s, y, 5)[1]/12*6
l = np.arange(0, 3000, dtype=float); d4 = (l+1)*(l+2)*(2*l+3)/6; lam = l*(l+3)
print("   covariant cutoff on S^4: minimal %.3f, conformal %.3f, dimension-zero, factor by factor %.3f, cutoff on sqrt(D4) %.3f" % (
    heat([lam], d4), heat([lam+2], d4), heat([lam, lam+2], d4), 2*heat([np.sqrt(lam*(lam+2))], d4)))
# --- 2. counts ---
print("2. counts: name, str1 (vacuum quartic), K (12 pi/G Lambda^2)")
for nm, s, c, w, v, z in (("SM, minimal Higgs", 4, 0, 45, 12, 0), ("SM+3nuR, minimal Higgs", 4, 0, 48, 12, 0), ("SM+3nuR, conformal Higgs", 0, 4, 48, 12, 0),
                          ("Boyle-Turok: 48 Weyl, 12 V, 36 dim-0", 0, 0, 48, 12, 36), ("N=4 SYM per vector, conformal", 0, 6, 4, 1, 0), ("N=2 vector multiplet, minimal", 2, 0, 2, 1, 0)):
    k = s+w-4*v
    print(f"   {nm:38s} str1={s+c+2*z+2*v-2*w:+d}  K={k+z:+d}" + (f" (energy cutoff {k+4*z:+d})" if z else "") + f"  with metric loops (Dona et al: -46) {k+z-46:+d}")
# --- 3. known masses (GeV, PDG-level) ---
mW, mZ, mH = 80.37, 91.19, 125.2; q = [172.6, 4.18, 1.27, .0935, .0047, .0022]; le = [1.777, .10566, .000511]
S = [mH]; V = [mW, mW, mZ]; F = [m for m in q for _ in range(6)]+[m for m in le for _ in range(2)]
sm = lambda x, p: float(np.sum(np.array(x)**p))
print("3. known: Sum_S m^2=%.0f, Sum_V m^2=%.0f, half Sum_W m^2=%.0f GeV^2 (must be equal)" % (sm(S, 2), sm(V, 2), sm(F, 2)/2))
print("   shortfall: scalars (%.0f GeV)^2, vectors (%.0f GeV)^2" % (sqrt(sm(F, 2)/2-sm(S, 2)), sqrt(sm(F, 2)/2-sm(V, 2))))
print("   str m^2=(%.0f)^2 neg, str m^4=-(%.0f)^4" % (sqrt(-(sm(S, 2)+3*sm(V, 2)-2*sm(F, 2))), (-(sm(S, 4)+3*sm(V, 4)-2*sm(F, 4)))**.25))
L = lambda x: float(sum(m*m*np.log((m/173.)**2) for m in x)); print("   known-particle part of 1/G / M_P^2: %.0e" % (abs(L(S)-3*L(V)+L(F))/12/pi/MP**2))
# --- 4. explicit finite spectra (heavy masses^2 re-solved from starting values; counts found by integer programming) ---
# conditions: str1 = K = 0 with the known fields included; Sum of m^2 (two), m^4, m^4 ln m^2 zero (known masses neglected)
lg = np.log
EX = {"attracts": [("S", 34, .0161), ("S", 2, 1.1465), ("V", 11, .0154), ("V", 1, .0911), ("V", 3, .5742), ("V", 1, .8569), ("W", 5, .3399), ("W", 3, .4014), ("W", 1, .4842), ("W", 2, 1.1456)],
      "repels": [("S", 29, .0184), ("S", 2, .0496), ("S", 3, .0999), ("S", 1, .7235), ("V", 13, .0155), ("V", 2, .7265), ("W", 3, .1669), ("W", 2, .3006), ("W", 3, .3717), ("W", 1, 1.0925)]}
for nm, e in EX.items():
    N = np.array([k for _, k, _ in e]); w1 = N*[dict(S=1, V=3, W=-2)[t] for t, _, _ in e]; w2 = N*[dict(S=1, V=-3, W=1)[t] for t, _, _ in e]
    f = lambda y: [w1@np.exp(y), w2@np.exp(y), w1@np.exp(2*y), w1@(np.exp(2*y)*y)]
    r = least_squares(f, lg([m for _, _, m in e]), xtol=1e-15, ftol=1e-15, gtol=1e-15); m = np.exp(r.x); K = w2@(m*r.x)
    print(f"4. SM + {N.sum()} heavy fields, str1={w1.sum()+28-90}, K0={w2.sum()+1-45+45}, residual {max(map(abs, f(r.x))):.0e}: 12pi/G={K:+.3f} M^2 -> gravity {nm}" + (f", masses {sqrt(m.min()*12*pi/K)*MP:.0e} to {sqrt(m.max()*12*pi/K)*MP:.0e} GeV" if K > 0 else ""))
# --- 5. SU(5)-like count: 48 Weyl, 24 vectors, 48 scalars passes the counts, fails str m^4 ---
print("5. three nuR + 12 equal heavy vectors: S4+3V4 <= %.4f W^2 but 2*W4 >= %.4f W^2 -> impossible" % (1/4+3*12/24**2, 2/3))
# --- 6. a strongly coupled scale-free theory: numbers from Donoghue & Menezes 1712.04468 Eqs 43, 44 ---
iG, Lam = .0095, -.0034; G = 1/(16*pi*iG)
print("6. QCD: G_ind=%.2f GeV^-2, rho G^2=%.4f, range %.4f to %.4f; observed 1e-123" % (G, Lam*G*G, Lam/(16*pi*.0065)**2, Lam/(16*pi*.0125)**2))
print("   scaled up to M_P: factor %.1e, |rho|^(1/4)=%.1e GeV" % (MP/sqrt(1/G), (abs(Lam)**.25)*MP*sqrt(G)))
