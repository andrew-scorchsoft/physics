"""Arithmetic behind the numbers in ../README.md, ../final.jsonl and ../draft.jsonl.
Sections 1, 5 and 7 back the three surviving predictions. Sections 2, 3, 4 and 6 back the four that were cut.
The search behind "soft, then stiff" in section 7 is in soft_stretch.py.
Published inputs are typed in with their source. No dataset is read. Needs numpy and scipy. Takes a few seconds."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

G, c, hbar = 6.67430e-11, 2.99792458e8, 1.054571817e-34
u, year = 1.66053907e-27, 3.156e7
PLANCK_RATE = np.sqrt(c**5 / (hbar * G))


def head(t): print("\n" + t + "\n" + "-" * len(t))


# ---------------------------------------------------------------- 1
head("1. Two small spheres, two paths each (setup of arXiv 1707.06050)")
M, d, dx, rho = 1e-14, 450e-6, 250e-6, 3510.
rate = G * M**2 / hbar * (1/(d-dx) + 1/(d+dx) - 2/d)          # entangling phase per second
CEIL = 0.081290                                               # Zenodo 25513293, two-path classical ceiling


def neg(phi, k=0.):
    """Negativity of |++> after entangling phase phi, each mass keeping a fraction exp(-k) of its coherence."""
    s = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    r = np.array([[0.25*np.exp(1j*phi*(a*b - a2*b2)/4 - k*((a != a2) + (b != b2))) for a2, b2 in s] for a, b in s])
    pt = r.reshape(2, 2, 2, 2).transpose(2, 1, 0, 3).reshape(4, 4)
    return max(0., -np.linalg.eigvalsh(pt)[0])


assert abs(neg(np.pi) - 0.5) < 1e-12 and abs(neg(1.) - 0.5*np.sin(0.5)) < 1e-12
phi_c = 2*np.arcsin(2*CEIL)
print(f"entangling rate {rate:.4f} rad/s; ceiling {CEIL} passed at phase {phi_c:.4f} rad, after {phi_c/rate:.2f} s with no other noise")
print(f"negativity at 2.5 s {neg(rate*2.5):.4f}; at 26 s {neg(rate*26):.3f} (greatest possible 0.5)")
best = lambda g: -minimize_scalar(lambda t: -neg(rate*t, g*t), bounds=(0.1, 40), method="bounded").fun
gc = brentq(lambda g: best(g) - CEIL, 1e-4, 0.05)
tb = minimize_scalar(lambda t: -neg(rate*t, gc*t), bounds=(0.1, 40), method="bounded").x
print(f"with ordinary coherence loss exp(-t/T) for each mass, passing the ceiling at all needs T > {1/gc:.1f} s (best run {tb:.1f} s)")


def classical(gg):
    """Largest negativity for least-noise classical gravity at noise ratio gg (formula in wave-1/t05-01/PROOF.md, section 0)."""
    f = lambda x: 0.25*(1 - np.exp(-gg*x)*np.cosh(x) - np.sqrt(np.exp(-2*gg*x)*np.sinh(x)**2 + 4*np.exp(-gg*x)*np.sin(x/2)**2))
    x = np.linspace(1e-4, 6, 200001)
    return max(0., -f(x).min())


assert abs(classical(1.) - CEIL) < 2e-6
print(f"classical ceiling rebuilt: ratio 1 gives {classical(1.):.6f}; certified discs (1.373) give {classical(1.373):.4f}; ratio 1.5 gives {classical(1.5):.4f}")
R = (3*M/(4*np.pi*rho))**(1/3)
selfrate = G*M**2/hbar * 2*(6/(5*R) - 1/dx)                   # |shift against own copy|, same units as `rate`
print(f"sphere radius {R*1e6:.3f} um; own-copy energy over cross energy = {selfrate/rate:.0f}, against the 1.414 needed to entangle")
print(f"loopholes in the same preprint: a steady push on the branches lifts the ceiling to {0.2245/2:.3f}, passed after {2*np.arcsin(0.2245)/rate:.1f} s")
print(f"heaviest interfered so far (170,000 Da) {1.7e5*u:.1e} kg, so 1e-14 kg is {M/(1.7e5*u):.0e} times heavier")

# ---------------------------------------------------------------- 2
head("2. (cut) Exactly relativistic classical gravity against the sky")
b = 6.957e8; Ms = 1.98847e30
gr = 4*G*Ms/(c**2*b)*180/np.pi*3600
print(f"starlight at the Sun's edge: Einstein {gr:.2f} arcsec, trace-only (gamma = -1) {(1-1)/2*gr:.2f}")
print(f"Cassini: gamma-1 = (2.1 +/- 2.3)e-5, trace-only -2, i.e. {(2+2.1e-5)/2.3e-5:,.0f} standard errors away")
print(f"Gravity Probe B: -37.2 +/- 7.2 mas/yr, trace-only 0, i.e. {37.2/7.2:.1f} standard errors away")

# ---------------------------------------------------------------- 3
head("3. (cut) Gravity at short range: sign of the correction, and lost dimensions")
frac = lambda x, a: 1 + a*(1+x)*np.exp(-x)                    # force over Newton's for a Yukawa term of strength a, x = r/range
print(f"strength -1, range 38.6 um: force is {frac(52/38.6,-1):.2f} of Newton's at 52 um, {frac(1,-1):.2f} at one range, {frac(.2,-1):.3f} at a fifth of a range")
print(f"quadratic gravity: 1 - 4/3 + 1/3 = {1-4/3+1/3:.0f}")


def ds(s, F, dF_max=60.):
    top = brentq(lambda lx: s*F(np.exp(lx)) - dF_max, -80, 80)
    P = lambda q: quad(lambda lx: np.exp(2*lx)*F(np.exp(lx))**q*np.exp(-s*F(np.exp(lx))), -60+0*top, top, limit=400, points=[top-6, top-12, top-20])[0]
    return 2*s*P(1)/P(0)


ghost = lambda x: x*(x+1)                                     # propagator 1/x - 1/(x+1): strengths add to -1
healthy = lambda x: 1/(1/x + (1/3)/(x+1))                     # 1/x + (1/3)/(x+1): a healthy scalar
for nm, F in (("strengths adding to -1", ghost), ("healthy +1/3 scalar  ", healthy)):
    print(nm, "dimension at diffusion times 1e-8, 1e-2, 1, 1e4:", " ".join(f"{ds(s,F):.3f}" for s in (1e-8, 1e-2, 1, 1e4)))
g = np.linspace(-14, 14, 2801)
area = np.trapezoid([ds(np.exp(t), healthy)-4 for t in g], g)
print(f"price rule for the scalar: area {area:.4f}, 4 ln(4/3) = {4*np.log(4/3):.4f}")
assert abs(area - 4*np.log(4/3)) < 2e-3 and abs(ds(1e-8, ghost) - 2) < 1e-3

# ---------------------------------------------------------------- 4
head("4. (cut) Gravity at long range")
r = np.logspace(-3, 3, 400); rng = np.random.default_rng(1); worst = 0
for _ in range(2000):
    n = rng.integers(1, 6); a = rng.exponential(1, n); L = 10**rng.uniform(-3, 3, n)
    pull = 1 + ((1 + r[:, None]/L)*np.exp(-r[:, None]/L)*a).sum(1)   # force over the massless part's
    worst = max(worst, np.diff(pull).max())
print(f"2,000 random healthy mixtures: largest rise of (force x r^2) with distance = {max(worst,0):.1e}")
assert worst < 1e-12
print(f"DESI 2024 combination: mu0 = 0.05 +/- 0.22. A 5-sigma excess at mu0 = 0.3 needs an error of {0.3/5:.2f}, {0.22/0.06:.1f} times smaller")

# ---------------------------------------------------------------- 5
head("5. Stop-start time and matter waves")
p = G*5.9722e24/(6.371e6*c**2)
pS = G*1.98847e30/(1.495979e11*c**2)                          # the Sun's share of the slowdown, at Earth's distance
print(f"stopped fraction from Earth's gravity {p:.2e}, from the Sun's {pS:.2e} ({pS/p:.0f} times more); Planck rate {PLANCK_RATE:.3e} per second")
print(f"at switching rate K a stop lasts 1/K = {1/PLANCK_RATE:.1e} s, and stops begin pK = {p*PLANCK_RATE:.1e} times a second (not K times)")
rng = np.random.default_rng(0); q, K, om, T, stopped = .02, 50., 3., 100., []
for _ in range(3000):                                         # random stops and starts, to test the formula q(1-q) om^2/K
    t, tot, off = 0., 0., rng.random() < q
    while t < T:
        step = min(rng.exponential(1/(K*(1-q)) if off else 1/(K*q)), T-t); tot += step*off; t += step; off = not off
    stopped.append(tot)
sim = -np.log(abs(np.exp(1j*om*np.array(stopped)).mean()))/T
print(f"formula check by simulation: {sim:.5f} against {q*(1-q)*om**2/K:.5f}")
assert abs(sim/(q*(1-q)*om**2/K) - 1) < .1
w = lambda m: m*u*c**2/hbar
need = lambda m, t, contrast: 2*p*w(m)**2*t/(-np.log(contrast))
# caesium: slow contrast decay time > 58 s, arms 1.9 um (2210.07289). rubidium: 28% contrast at 54 cm, two 1.04 s drifts (1604.07810).
# sodium clusters: 170,000 Da, 0.983 m between gratings of 133 nm, 160 m/s, visibility 0.10 (2507.21211), all loss blamed on the stops.
for nm, m, t, C in (("caesium, 1.9 um  ", 132.905, 58, np.exp(-1)), ("rubidium, 54 cm  ", 86.909, 2.08, .28), ("clusters, 133 nm ", 1.7e5, 2*.983/160, .10)):
    print(f"{nm} switching rate must exceed {need(m,t,C):.1e} per second = {need(m,t,C)/PLANCK_RATE:.3g} Planck rates")
# rubidium arms open and close steadily, so the time spent further apart than L is 2.08 (1 - L/54 cm) seconds
print(f"so stops at the Planck rate are excluded unless they are shared over more than {54*(1 - PLANCK_RATE/need(86.909, 2.08, .28)):.0f} cm")
k = 2*p*w(86.909)**2/PLANCK_RATE; kS = k*(p+pS)/p
print(f"counting the Sun's slowdown too, more than {54*(1 + np.log(.28)/kS/2.08):.0f} cm, and strontium-87 contrast after 1 s is {np.exp(-kS):.0e}")
print(f"strontium-87 switching at the Planck rate: contrast falls as exp(-{k:.2f} t), so {np.exp(-k):.2f} after 1 s, {np.exp(-2*k):.2f} after 2 s, {np.exp(-9*k):.0e} after 9 s")
print(f"mass-87 atoms against mass-133 atoms: loss rate should differ by (133/87)^2 = {(132.905/86.909)**2:.2f}")
wSr = 2*np.pi*429.228e12
print(f"for comparison, 118 s of clock coherence needs only {p*wSr**2*118:.1e} per second")

# ---------------------------------------------------------------- 6
head("6. (cut) Leftover mirror particles and the Higgs boson")
for n, nm in ((1, "one extra heavy quark"), (2, "one extra family"), (6, "three mirror families")):
    x = (1+n)**2
    print(f"{nm}: gluon-fusion rate about {x} times the Standard Model's; CMS has 0.97 (+0.08 -0.07), so {(x-.97)/.08:.0f} errors away")
print(f"light neutrino kinds 2.9963 +/- 0.0074: 2 is {(2.9963-2)/.0074:.0f} errors away, 4 is {(4-2.9963)/.0074:.0f}")

# ---------------------------------------------------------------- 7
head("7. A lighter but more compact neutron star")
C = lambda m, rkm: G*m*Ms/(rkm*1e3*c**2)
z = lambda x: 1/np.sqrt(1-2*x) - 1
for m, rk in ((2.02, 13.0), (1.94, 10.5)):
    print(f"{m} suns, {rk} km: compactness {C(m,rk):.3f}, surface redshift {z(C(m,rk)):.3f}")
print(f"1.94-sun star is less compact than the heaviest if its radius exceeds {13.0*1.94/2.02:.2f} km; it sits {13.0*1.94/2.02-10.5:.1f} km inside that line")
print(f"ceiling 0.354: redshift {z(.354):.2f}; light can circle outside a star above 1/3 = 0.333")
print("our rerun of star-compactness/scripts/diag.py, seeds 1 to 4: 1,373 models drawn, 169 pass the mass and radius cuts, 3 have a second family, 0 have the lighter star more compact")
print(f"so '1 in 1,860' counts models drawn. At the same pass rate that is about 1 in {1860*169/1373:.0f} realistic ones")
