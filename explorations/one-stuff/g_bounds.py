"""D263 route G: bounds on the non-massless share of gravity (section 3 of G-RELATIVISTIC.md).
Every spectral weight is >= 0, so limits on one Yukawa term become limits on any mixture.
Inputs (1 sigma): Cassini gamma-1 = (2.1+-2.3)e-5; LLR alpha(4e8 m) = (-3.7+-4.5)e-12;
extra perihelion advances of five planets from EPM2011 (arXiv:1306.3043, Table 4)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.stats import norm
from scipy.special import k1
from scipy.optimize import linprog

AU, c, Rs, pc = 1.496e11, 2.998e8, 6.957e8, 3.086e16
uas = np.pi / 180 / 3600 * 1e-6
def upper(mean, sig):                # 95% limit, flat prior on a quantity known to be >= 0
    p0 = norm.cdf(mean / sig)
    return mean + sig * norm.isf(0.05 * p0)
s = upper(-2.1e-5, 2.3e-5)
print(f"Cassini: 1-gamma < {s:.2e}  -> f2 < {2*s:.1e}, f0 < {s/2:.1e}")
s2 = 1.6449 * 2.3e-5
print(f"  if centred on zero instead (sensitivity): f2 < {2*s2:.1e}, f0 < {s2/2:.1e}")
print("  pure massive/continuum gamma=1/2 is off by %.0f sigma" % ((0.5 + 2.1e-5) / 2.3e-5))
sd = np.hypot(.001, .002); u = upper(-.001, sd)
print(f"LARES 2: 1-mu < {u:.1e} -> f2 < {4*u:.1e}, f0 < {u:.1e}")
u = upper(3.7e-5, 6.3e-5)
print(f"Double pulsar flux deficit < {u:.1e} -> f2 < {24/5*u:.1e}, f0 < {6/5*u:.1e} (leading order)")
u = upper(.03, .09); print(f"ESO 325-G004: 1-gamma < {u:.2f} -> f2 < {2*u:.2f}, f0 < {u/2:.2f}; "
      f"gamma=1/2 off by {(0.97-.5)/.09:.1f} sigma")
u = upper(0.05, .22); print(f"DESI+: mu0 < {u:.2f}; the screened share needs only mu0 = s/3 <= 0.33")

prec = lambda a, lam: np.pi * (a / lam)**2 * np.exp(-a / lam)       # advance per orbit / alpha
aL, aM = 3.844e8, 1.524 * AU
# a/AU, period/yr, advance and error in microarcsec/yr
planets = dict(Mercury=(.387, .2408, -20, 30), Venus=(.723, .6152, 26, 16), Earth=(1, 1, 1.9, 1.9),
               Mars=(1.524, 1.881, -.20, .37), Saturn=(9.58, 29.46, -3.2, 4.7))
llr = upper(-3.7e-12, 4.5e-12) * prec(aL, 4e8)
adv = {k: upper(v[2], v[3]) * uas * v[1] for k, v in planets.items()}
print(f"LLR alpha(4e8 m) < {llr/prec(aL,4e8):.1e}; advances (rad/orbit) <", {k: f"{v:.1e}" for k, v in adv.items()})

lam = np.logspace(8, 27, 381); n = len(lam)
b = 1.6 * Rs
y = AU / lam
dyn = (1 + y) * np.exp(-y); lig = (b / lam) * k1(b / lam)
cas = np.concatenate([dyn - .75 * lig, dyn])          # 1-x per unit alpha_2, alpha_0
two = lambda f: np.concatenate([f, f])
A = np.array([cas / (s / 2), -cas / (2.1e-5 / 2 + 2.3e-5), two(prec(aL, lam)) / llr]
             + [two(prec(v[0] * AU, lam)) / adv[k] for k, v in planets.items()])
def best(lo, hi, use):
    ok = two((lam >= lo) & (lam <= hi))
    B = A[use][:, ok]; w = np.minimum(10, 1 / np.maximum(B.max(axis=0), .1))   # column scaling
    W = w.max(); r = linprog(-w / W, A_ub=B * w, b_ub=np.ones(len(use)), bounds=(0, 1), method='highs')
    assert r.status == 0, r.message
    j = np.flatnonzero(r.x > 1e-9); L = np.concatenate([lam, lam])[ok][j]
    return -r.fun * W, L[np.argmax(r.x[j] * w[j])]
print("== largest total non-massless strength, any positive mixture with ranges in the band ==")
print("   lambda band (m)          all data     without Cassini gamma")
for lo, hi in [(1e8, 1e27), (1e8, 1e9), (1e9, 1e11), (1e11, 1e13), (1e13, 1e15), (1e15, 2e15), (2e15, 1e27)]:
    p, q = best(lo, hi, list(range(8))), best(lo, hi, list(range(2, 8)))
    f = lambda v: f"{v[0]:.1e} (at {v[1]:.0e} m)" if v[0] < 1 else "none (exceeds gravity itself)"
    print(f"   {lo:.0e} - {hi:.0e}   {f(p)}   {f(q)}")

print("== where is linear response safe?  r_V=(r_g lam^2)^(1/3) < r ==")
for name, M, r in [("Sun, Cassini ray", 1, b), ("Sun, Mars", 1, aM), ("Earth, Moon", 3.0e-6, aL),
                   ("Galaxy 1.5e11 Msun, 2 kpc", 1.5e11, 2e3 * pc)]:
    lv = np.sqrt(r**3 / (2953 * M)); print(f"  {name:28s} lam < {lv:.1e} m = {lv/pc:.2g} pc")
print("  critical density: 2GM/c^2 / r^3 = (H/c)^2 for a ball of mean density rho_c, so a "
      "horizon-range medium is linear only below rho_c")
print("== DGP-like screened continuum, flat-space formula of hep-ph/0212069 ==")
Gpc = 1e9 * pc
def rc(rg, a, dphi): return np.sqrt(2) * .75 * np.pi * a**1.5 / np.sqrt(rg) / dphi / Gpc
print("  check, Moon at 6 Gpc: %.1e (paper: 1.4e-12)" % (rc(8.86e-3, aL, 1) / 6))
dl = (3.7 + 9.0) * 1e-12 * prec(aL, 4e8); dm = (.20 + .74) * uas * 1.881
print(f"  Moon: r_c > {rc(8.86e-3,aL,dl):.2f} Gpc;  Mars (EPM errors taken at face value): r_c > {rc(2953,aM,dm):.0f} Gpc")
