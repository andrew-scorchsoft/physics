"""The README's tables: margins against blur length for each version, and what each escape would take."""
import csv, json, os
import numpy as np
import blur as B
OUT = os.path.join(B.HERE, "../results")
LS = (.015, .05, .1, .3, 1, 3, 10, 30, 37, 40, 100, 300, 1000)            # micrometres
LAB = ("sodium", "pathfinder")
def lg(x): return "%+.1f" % np.log10(x)

def margins():
    """log10 of (energy made / 3.58, the most the expansion allows). Sodium alone, then Pathfinder alone."""
    rows = []
    for sh in ("gauss", "yukawa2", "yukawa"):
        for l in LS:
            R = B.SHAPES[sh](B.k*l*1e-6); one = np.ones_like(R); r = [sh, l]
            D = [B.least_D(t, R, R) for t in B.TESTS]
            for t in LAB: r.append(lg(B.q_of(B.least_D(t, R, R), R)/B.QB))             # (b) N = R
            for t in LAB: r.append(lg(B.least_q(t, R, False)/B.QB))                    # (c) best N(k), smooth matter
            for t in LAB: r.append("%.2g" % cut(B.least_D(t, R, one)))                 # (a) white N: cut-off the travelling waves need
            r += [lg(max(D[:3])/B.D_LIGO), lg(max(D)/B.D_LIGO)]                        # least noise over LIGO's most, without and with X-rays
            rows.append(r)
    head = ["R", "l_um", "b_sodium", "b_pathfinder", "c_sodium", "c_pathfinder", "a_cutoff_m_sodium", "a_cutoff_m_pathfinder", "D_over_LIGO_no_xray", "D_over_LIGO_with_xray"]
    with open(os.path.join(OUT, "margins.csv"), "w", newline="") as fh: w = csv.writer(fh); w.writerow(head); w.writerows(rows)
    return head, rows

def cut(D, q=B.QB): return B.RH*(D/(18*np.pi**2*q))**(1/3)                # sharp cut-off length, waves of wavenumber above 1/length not made

def lower_edge(xray, sh="gauss"):
    """Shortest blur for which some noise is both enough for the lab tests and quiet enough for LIGO (N = R)."""
    from scipy.optimize import brentq
    T = list(B.TESTS)[:4 if xray else 3]
    f = lambda y: np.log(max(B.least_D(t, B.SHAPES[sh](B.k*np.exp(y)), B.SHAPES[sh](B.k*np.exp(y))) for t in T)/B.D_LIGO)
    return np.exp(brentq(f, np.log(1e-9), np.log(1e-3)))

def two_lengths(l=37e-6):
    """Version (c) with Gaussians: R = exp(-k^2 l^2), N = exp(-k^2 L^2). Energy against L/l. Infinite loss from L = sqrt(2) l."""
    R = B.SHAPES["gauss"](B.k*l); out = []
    for x in (.5, .8, 1, 1.1, 1.2247, 1.35, 1.41):
        D = B.integ(B.weight("pathfinder", False)*np.exp(-(B.k*l)**2*(2 - x*x)))/B.LPF_S
        out.append((x, D, B.q_of(D, np.exp(-(B.k*l*x)**2))/B.QB))
    return out

def waves(l, shape="gauss"):
    """Peak energy per ln k today over critical, and its frequency in Hz. To set against the limits on waves turned into light
    by the Galaxy's magnetic field, 2309.14765 Fig. 3, read by eye in LIGHT below for a strong and a weak field."""
    N = B.SHAPES[shape](B.k*l); D = max(B.least_D(t, N, N) for t in list(B.TESTS)[:3])
    e = 3*D*B.RH**3/(18*np.pi**2)*B.k**3*N*.33; i = e.argmax()                # .33: thinned by the expansion
    return e[i], B.k[i]*B.C/2/np.pi
LIGHT = ((13, 21, 24), (14, 18.5, 21))                                       # log10 of frequency, limit for 10 and for 1 microgauss
def light(f): return [np.interp(np.log10(f), [x[0] for x in LIGHT], [x[i] for x in LIGHT]) for i in (1, 2)]

def escapes():
    a = json.load(open(os.path.join(OUT, "anyshape.json"))); q = a["pathfinder"]["least_q"]; qs = a["sodium"]["least_q"]
    yr = 3.156e7; out = dict(least_q=q, least_q_sodium=qs, wave_noise_over_still_noise=B.QB/q)
    out["seconds the waves may live"] = .3/(q*B.H0)                       # steady energy under 0.3 of critical
    out["years since switch-on, planets' orbits"] = 1.1e-17/2/(q*B.RHOC*B.H0)/yr   # 1306.5534 at Saturn; light counts double
    out["critical densities made per second"] = q*B.H0
    out["expansion rate over today's, if waves gravitate"] = (q/4)**(1/3)
    a = a["pathfinder"]; R = np.interp(np.log(B.k), np.log(a["k_per_m"]), a["R"], left=1., right=0.)
    pk = B.k[(B.k**2*R*np.sqrt(B.weight("pathfinder", False))*(B.k > 1e3)).argmax()]
    out["damping must grow as k to this power"] = np.log(q*B.H0/.3/1e-17)/np.log(pk/(2*np.pi*100/B.C))   # LIGO's 100 Hz waves live 1e17 s
    return out

if __name__ == "__main__":
    h, r = margins(); print(" ".join("%11s" % x[:11] for x in h)); [print(" ".join("%11s" % str(x) for x in y)) for y in r]
    print("lower edge of the window (m): sodium, Pathfinder and heat %.3g; with X-rays %.3g" % (lower_edge(False), lower_edge(True)))
    for x in two_lengths(): print("noise length %.3f of blur: D %.2e, energy over limit 10^%.2f" % (x[0], x[1], np.log10(x[2])))
    for l in (1, 2, 3, 5, 10, 37):
        e, f = waves(l*1e-6); print("blur %2d um: waves 10^%.1f of critical at %.1e Hz. Limit from light 10^%.1f (strong field), 10^%.1f (weak)" % (l, np.log10(e), f, *light(f)))
    for x, y in escapes().items(): print("%-50s %.3g" % (x, y))
