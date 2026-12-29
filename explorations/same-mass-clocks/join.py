"""One calculation from the inside of a source to clocks, falling and light. D259, lead.

Source: identical closed quantum pairs, H = 2 sqrt(p^2+m^2) + kappa r (s wave), string stress kept.
Field:  one static field phi, (lap - mu^2) phi = 4 pi g Q rho, solved on a grid.
Metric: g00 = -(1+2phi), gij = (1-2 gamma phi) delta_ij, h0i from a vector response.
Then: counts carried by light between two clocks, a dropped body, a light ray, the sign of dragging.
Every ingredient is then removed in turn. hbar = c = 1. Synthetic test, not data.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq

def pair(m, kappa, level=0, N=160, grow=1.0):
    """Energy, gaps and charges of one pair; lengths scale with the string."""
    L = grow * (22.0 / np.sqrt(kappa) if m**2 < kappa else 22.0 / (m * kappa) ** (1 / 3))
    n = np.arange(1, N + 1); p = n * np.pi / L
    a, b = np.meshgrid(n, n)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = 2 * L / np.pi**2 * (((-1.0) ** (a - b) - 1) / (a - b) ** 2 - ((-1.0) ** (a + b) - 1) / (a + b) ** 2) / 2
    r[np.diag_indices(N)] = L / 2
    w = np.sqrt(p**2 + m**2)
    E, U = np.linalg.eigh(np.diag(2 * w) + kappa * r)
    v = U[:, level]
    own = (v**2 * 2 * m**2 / w).sum()          # trace of the two particles
    V = kappa * v @ r @ v                      # string energy; its trace is V + rV' = 2V
    return dict(E=E[level], gap=E[1] - E[0], trace=own + 2 * V, nostress=own + V, kin=(v**2 * 2 * (w - m)).sum())

def tuned(m, E0, level=0):
    k = brentq(lambda s: pair(m, np.exp(s), level)["E"] - E0, -12, 3, xtol=1e-13)
    s = pair(m, np.exp(k), level)
    # The box is finite. Its wall carries stress -L dE/dL, found from two separate boxes.
    e = [pair(m, np.exp(k), level, grow=1 + x)["E"] for x in (-1e-3, 1e-3)]
    s["wall"] = -(e[1] - e[0]) / 2e-3
    s["nowall"] = s["trace"]; s["trace"] += s["wall"]
    return s

def field(Q, g=1.0, mu=0.0, R=1.0, rmax=400.0, n=80000):
    """Grid solution for a uniform ball of total charge Q. Returns phi(r)."""
    h = rmax / n; r = np.arange(1, n + 1) * h
    frac = np.clip((R + h / 2 - r) / h, 0, 1)
    rho = Q * frac * r / (4 * np.pi * (frac * r * r).sum() * h) * 4 * np.pi * g
    d = -(2 / h**2 + mu**2) * np.ones(n); up = np.ones(n) / h**2; lo = np.ones(n) / h**2
    d[-1] = -(1 / h + mu); lo[-2] = 1 / h; rhs = rho.copy(); rhs[-1] = 0
    ab = np.zeros((3, n)); ab[0, 1:] = up[:-1]; ab[1] = d; ab[2, :-1] = lo[:-1]
    u = solve_banded((1, 1), ab, rhs)
    return lambda x: np.interp(x, r, u) / x

def observe(phi, gamma, k=1.0, a=2.0, b=20.0, bray=3.0):
    g00 = lambda r: 1 + 2 * k * phi(r); idx = lambda r: np.sqrt((1 - 2 * gamma * phi(r)) / (1 + 2 * phi(r)))
    fly = quad(idx, a, b, limit=200, points=[3, 5, 10])[0]
    emit = np.array([0.0, 1e6])                           # proper time of the lower clock
    recv = (emit / np.sqrt(g00(a)) + fly) * np.sqrt(g00(b))
    shift = (recv[1] - recv[0]) / 1e6 - 1                 # excess counts of the upper clock per lower tick
    e = 0.05; dphi = lambda r: (phi(r + e) - phi(r - e)) / (2 * e)
    acc = -k * dphi(a)
    dn = lambda r: (idx(r + e) - idx(r - e)) / (2 * e)
    def ray(s, y):                                        # d/ds(n t) = grad n
        x, z, px, pz = y; r = np.hypot(x, z); n = idx(r)
        return [px / n, pz / n, dn(r) * x / r, dn(r) * z / r]
    s = solve_ivp(ray, (0, 600), [bray, -300, 0, idx(300.0)], rtol=1e-9, atol=1e-12, max_step=2)
    bend = -s.y[2, -1] / s.y[3, -1]
    return shift, acc, bend

def drag(kind):
    """Sign of h0x at the current, one Fourier mode; Einstein's answer is negative here."""
    k2, J = 1.7, 1.0
    if kind == "settles": return J / k2                   # minimises k2 h^2/2 - h J
    if kind == "constraint": return -4 * np.pi * 4 * J / k2  # stationary point fixed by the momentum constraint
    return 0.0

E0 = 3.0; eps = 1e-4
states = [("heavy, slow", tuned(1.45, E0)), ("middle", tuned(1.0, E0)), ("massless, fast", tuned(0.0, E0)),
          ("middle, excited", tuned(1.0, E0, 1)), ("structureless", dict(E=E0, gap=0, trace=E0, nostress=E0, kin=0, nowall=E0))]
geo = observe(field(eps), 1.0)
print("Einstein's static field, compactness 1e-4 (weak-field input gamma=1)")
print("   shift %.6e  exact %.6e | acc %.6e  exact %.6e | bend %.5e  4GM/b %.5e" % (geo[0], np.sqrt((1-2*eps/20)/(1-2*eps/2))-1, geo[1], -eps/4, geo[2], 4*eps/3))
print("\nSame energy, different clocks inside. All ratios are to the first row's observables.")
base = observe(field(eps * states[0][1]["trace"] / E0), 1.0)
for name, s in states:
    o = observe(field(eps * s["trace"] / E0), 1.0)
    print(f"   {name:16s} E={s['E']:.9f} inner freq={s['gap']:.5f} kinetic={s['kin']:.4f} charge/E={s['trace']/s['E']:.7f} (box wall left out {s['nowall']/s['E']:.7f})"
          "  shift, fall, bend: " + " ".join(f"{x/y:.7f}" for x, y in zip(o, base)))
    assert abs(s["trace"] / s["E"] - 1) < 1e-6 and all(abs(x / y - 1) < 1e-6 for x, y in zip(o, base))
gaps = [s["gap"] for _, s in states[:3]]; print("   range of inner frequency at fixed energy: x%.2f" % (max(gaps) / min(gaps)))

print("\nRemove one ingredient at a time (ratios to Einstein's static values; spread = fast/slow source)")
def row(label, q="trace", g=1.0, mu=0.0, gamma=1.0, k=1.0, dr="constraint", E2=1.0):
    f = lambda s: observe(field(eps * s[q] / E0, g, mu), gamma, k)
    A, B = f(states[2][1]), f(states[0][1])
    far = field(eps * states[0][1][q] / E0, g, mu); slope = np.log(far(40.) / far(20.)) / np.log(2)
    print(f"   {label:38s} shift {B[0]/geo[0]:+.4f}  fall {B[1]/geo[1]:+.4f}  light {B[2]/geo[2]:+.4f}  fast/slow {A[0]/B[0]:.4f}"
          f"  slope {slope:+.2f}  dragging {'Einstein' if drag(dr)<0 else ('none' if drag(dr)==0 else 'backwards')}")
    return A, B, slope
full = row("everything kept (Einstein's form)")
ns = row("drop the string's stress", q="nostress")
kn = row("charge = inner kinetic energy", q="kin")
row("give the field a range of 10", mu=0.1)
row("flip the sign of the field's stiffness", g=-1.0)
row("one clock/body couples 1% more", k=1.01)
row("common mass scale only (gamma=-1)", gamma=-1.0, dr="none")
row("no bending of space (gamma=0)", gamma=0.0, dr="none")
row("matter an onlooker: field settles", dr="settles")
row("structureless source instead (q=E)", q="E")
assert abs(full[0][0] / full[1][0] - 1) < 1e-6 and ns[0][0] / ns[1][0] < 0.8 and kn[0][0] / kn[1][0] > 3
print("PASS")
