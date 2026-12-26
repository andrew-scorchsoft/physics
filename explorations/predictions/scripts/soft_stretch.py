"""Does a lighter, more compact neutron star need an ABRUPT change in its matter? No: a long soft stretch is enough.
Toy matter: a polytrope up to pressure pt, then a stretch where the squared sound speed is only `soft` (light = 1) while the
energy density grows by the factor 1 + rise, then the stiffest matter allowed. Units G = c = density at pt = 1. No dataset.
    python soft_stretch.py            worked examples, tested for stability by a radial mode (seconds)
    python soft_stretch.py search     random hill-climb at several values of `soft` (about 5 minutes; a search, not a proof)"""
import sys, time
import numpy as np
from scipy.integrate import solve_ivp


def star(pc, pt, gam, rise, soft, mode=False):
    et = 1 + pt/(gam-1); pe = pt + soft*et*rise
    def E(p):                                                 # energy density and squared sound speed
        if p < pt: e = (max(p, 1e-300)/pt)**(1/gam) + p/(gam-1); return e, gam*p/(e+p)
        if p < pe: return et + (p-pt)/soft, soft
        return et*(1+rise) + (p-pe), 1.
    def rhs(r, y):
        p, m = y[:2]; e, c = E(p); f = 1-2*m/r; x = (m + 4*np.pi*r**3*p)/(r*r*f); w = e+p; d = [-w*x, 4*np.pi*r*r*e]
        if mode:                                              # Chandrasekhar's radial equation at zero frequency
            z, q, nu = y[2:]; W = np.exp(3*nu)/np.sqrt(f)/r**2
            d += [q/(W*c*w), -W*(w*x*x + 4*x*w/r - 8*np.pi*w*p/f)*z, x]
        return d
    r = 1e-4; e, c = E(pc); y = [pc, 4*np.pi/3*r**3*e] + ([1., 3/r*c*(e+pc)/r**2, 0.] if mode else []); bad = False
    for t in [b for b in (pe, pt) if b < pc*(1-1e-9)] + [1e-7*pt]:
        ev = lambda r, y, t=t: y[0]-t
        ev.terminal, ev.direction = True, -1
        s = solve_ivp(rhs, (r, 80), y, events=ev, rtol=1e-8 if mode else 1e-7, atol=1e-13)
        r = s.t[-1]; y = s.y[:, -1].copy(); y[0] = t*(1-1e-10); bad |= mode and bool((s.y[2] <= 0).any())
    return y[1], r, (not bad and y[3] >= 0) if mode else None


def family(pt, gam, rise, soft, mode=False):
    """(heaviest stable star, most compact lighter stable star), each as mass, radius, compactness."""
    et = 1 + pt/(gam-1); pe = pt + soft*et*rise
    if gam*pt/(et+pt) > 1: return None
    p = np.r_[np.geomspace(pt*.1, pt*.999, 12), np.linspace(pt, pe, 8)[1:], pe*np.geomspace(1.02, 60, 34)]
    M, R, S = zip(*(star(q, pt, gam, rise, soft, mode) for q in p)); M, R = np.array(M), np.array(R); up = np.diff(M) > 0
    ok = np.array(S) if mode else np.r_[up, False] | np.r_[False, up]
    if not ok.any(): return None
    i = np.argmax(np.where(ok, M, 0)); j = np.where(ok & (M < .999*M[i]))[0]
    if not len(j): return None
    j = j[np.argmax((M/R)[j])]
    return (M[i], R[i], M[i]/R[i]), (M[j], R[j], M[j]/R[j])


if sys.argv[1:] == ["search"]:
    rng = np.random.default_rng(1); lo, hi = np.log([.003, 2, .1]), np.log([1, 8, 12])
    for soft in (.05, .1, .15, .2, .26, .29, 1/3):
        pop, t0 = [], time.time()
        while time.time()-t0 < 45:
            x = np.log([rng.uniform(.01, .4), rng.uniform(2, 5), rng.uniform(.3, 5)]) if len(pop) < 40 else pop[rng.integers(8)][1] + rng.normal(size=3)*[.25, .1, .25]*rng.choice([1, .3])
            if (x < lo).any() or (x > hi).any(): continue
            try: o = family(*np.exp(x), soft)
            except ValueError: continue
            if o: pop = sorted(pop + [(o[1][2]/o[0][2], x)], key=lambda z: -z[0])[:40]
        print(f"squared sound speed in the soft stretch {soft:.2f}: best (lighter star's compactness)/(heaviest star's) = {pop[0][0]:.2f}", flush=True)
else:
    a = family(.1, 2.5, 3., 1.)                               # planted control: no soft stretch at all
    assert a[1][2] < a[0][2]; print("control with no soft stretch: the heaviest star is the most compact")
    for par in ((.128, 3.83, 3.2, .14), (.1, 3., 4., .2), (.16743845, 3.930797, 1.62119937, .29)):
        h, l = family(*par, mode=True); assert l[2] > h[2]
        print(f"soft stretch with squared sound speed {par[3]}: heaviest star has compactness {h[2]:.3f}; one {100*(1-l[0]/h[0]):.1f}% lighter has {l[2]:.3f}. Both pass the radial stability test")
