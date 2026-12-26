"""The headline number. How far do the sodium clusters (2507.21211) and LIGO contradict each other,
whatever the arrangement of mass inside the cluster?

Theorem (proof in paper/note.tex). Let a rigid body have mass density m >= 0, total mass M, kept
inside a ball of radius R and volume V. If the two paths are s > 2R apart, the copies don't touch, so
    int (m(x) - m(x-s))^2 d^3x = 2 int m^2 >= 2 M^2/V        (Cauchy-Schwarz).
When they're closer than that the integral is at least zero. So over a flight in which the gap
rises evenly from 0 to s_max and falls back, the loss exponent is at least
    2 K a (M^2/V) T (1 - 2R/s_max),    a = alpha - beta >= (2/3) alpha.
A uniform ball does slightly better than this because it also loses contrast while the copies overlap.

The body need not be rigid. While the copies are apart the loss acts on the left and the right of
the block B that links the paths, each time by at least exp(-K a (M^2/V) dt), whatever the parts are
doing. So the trace norm of B falls at least that fast. The contrast is |Tr B|. It obeys the same
ceiling IF THE INSIDE STARTS IN THE SAME STATE ON BOTH PATHS, UNCORRELATED WITH THE PATH, because then
the two are equal at the start. Our first wording had no condition: FALSE, see counterexample(). Our
second said only 'the same state': also FALSE for a mixed inside, see correlated_start().

Averages: the published allowed loss is one number for the whole beam. So we ask for the alpha at which
the beam-averaged fringe falls as much as it does at the experiment's own 95% limit."""
import csv, os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # small matrices: extra threads only slow it down
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, sici, spherical_jn
import interference as si

HERE = os.path.dirname(os.path.abspath(__file__))
RHO = si.RHO                    # kg/m^3, the density the experiment's supplement uses (sec. 1.3)
H0_LVK = 67.9e3/3.0856776e22    # 2608.23477 and 2605.05375 define Omega with 67.9 km/s/Mpc
eps0, lamL = 8.8541878e-12, 266e-9


def radius(M, rho=RHO): return (3*M/(4*np.pi*rho))**(1/3)


def ceiling(om25, published=True):
    """LIGO's ceiling on 1/alpha. published: eq. tensorbound of 2605.05375 (constant friction).
    Otherwise the same source over the real expansion history (cutoffs.ligo's integral)."""
    pre = 12*np.pi**2 if published else 6*np.pi**2/si.ligo(1.)[1]
    return pre*om25*(H0_LVK/(2*np.pi*25))**3


def per_alpha(M, v, rho=RHO, how="any", R=None):
    """Loss exponent per unit alpha. how='any': the theorem. 'ball': uniform ball."""
    R = radius(M, rho) if R is None else R
    dens = M/(4/3*np.pi*R**3); s = si.h/(M*v)*si.L/si.d; y = 2*R/s
    gone = np.maximum(0, 1 - y) if how == "any" else 1 - 3/8*y    # a ball's overlap 1 - 1.5t + .5t^3 averages 3/8
    return 2*si.K*(2/3)*dens*M*(2*si.L/v)*gone


_z = np.linspace(1e-6, 10, 4001)
def allowed(M, v, rho=RHO, tau=2.84e15, width=10e-9):
    """The experiment's R_l exponent (Methods, 'Macroscopicity assessment') at its 95% limit."""
    R = radius(M, rho); LT = M*v*si.d**2/si.h
    I = np.trapezoid(np.exp(-_z**2/2)*spherical_jn(1, R/width*_z)**2*si.f(si.d/width*si.L/LT*_z), _z)
    return 2*np.sqrt(2/np.pi)*(3*si.hbar*M/(R*si.hbar/width*si.me))**2*si.L/(v*tau)*I


def fringe(M, v, P=(62e-3, 15.2e-3, 68e-3), wy=(620e-6, 575e-6, 575e-6), vol=4.5):
    """S_1 and S_0 of the quantum model in the paper's Methods, with its powers, beam heights and
    polarisability per atom (vol, cubic angstroms). M and v can be arrays."""
    kDa = M/si.u/1e3; xi = si.L/(M*v*si.d**2/si.h)
    n0 = [8*(.537*kDa - 1.5)*1e-20*p*lamL/(np.sqrt(2*np.pi)*si.h*si.C*w*v) for p, w in zip(P, wy)]
    phi = np.sqrt(8/np.pi)*(-4*np.pi*eps0*vol*1e-30*M/si.MN)*P[1]/(si.hbar*si.C*eps0*wy[1]*v)
    def B(n, x, n0, phi):
        co, io = phi*np.sin(np.pi*x), n0/2*np.cos(np.pi*x)
        return np.exp(-n0/2)*(((co - io)/(co + io) + 0j)**(n/2)*jv(n, np.sign(co + io)*np.sqrt(co**2 - io**2 + 0j))).real
    one = B(1, 0, n0[0], 0.)*B(2, xi, n0[1], phi)*B(1, 0, n0[2], 0.)
    return one, B(0, 0, n0[0], 0.)*B(0, 0, n0[1], phi)*B(0, 0, n0[2], 0.)


def factor(how="any", om25=7.5e-10, published=True, rho=RHO, weight="fringe",
           masses=(143., 197.), vmean=160., vsd=10., eps_width=10e-9):
    """Least 1/alpha the clusters need, over LIGO's ceiling. Above 1 is a contradiction."""
    M = np.linspace(*masses, 13)*1e3*si.u if masses[0] < masses[1] else np.array([masses[0]])*1e3*si.u
    x = np.linspace(-2.5, 2.5, 11) if vsd else np.array([0.])
    w, e, k = [], [], []
    for m in M:
        for t in x:
            v = vmean + vsd*t
            w.append(np.exp(-t*t/2)*(abs(fringe(m, v)[0]) if weight == "fringe" else 1))
            e.append(allowed(m, v, rho, width=eps_width)); k.append(per_alpha(m, v, rho, how))
    w, e, k = map(np.array, (w, e, k)); w /= w.sum()
    left = (w*np.exp(-e)).sum()                                 # fringe left at the experiment's limit
    alpha = brentq(lambda la: (w*np.exp(-k*np.exp(la))).sum() - left, np.log(1e55), np.log(1e75))
    return 1/np.exp(alpha)/ceiling(om25, published)


def cases():
    one = dict(masses=(172., 172.), vsd=0.)
    return [
        ("any mass inside the cluster, beam average", factor()),
        ("the same, log-uniform prior", factor(om25=2.6e-10)),
        ("uniform ball, beam average", factor("ball")),
        ("any mass, mean cluster only", factor(**one)),
        ("any mass, flat weights", factor(weight="flat")),
        ("any mass, all clusters 143 kDa", factor(masses=(143., 143.))),
        ("any mass, all clusters 197 kDa", factor(masses=(197., 197.))),
        ("any mass, speed 5% faster", factor(vmean=168.)),
        ("any mass, density 5% lower", factor(rho=.95*RHO)),
        ("any mass, LIGO ceiling with the real expansion history", factor(published=False)),
        ("any mass, full positivity (beta <= alpha/4)", 9/8*factor()),
        ("all choices that lower it at once", factor(masses=(197., 197.), rho=.95*RHO)),
        ("all choices that raise it at once", 9/8*factor(masses=(143., 143.), rho=1.05*RHO, published=False)),
    ]


def window_rows():
    """The authors' three volumes for the mean cluster (rows of the paper's table), and nuclei.
    'any' and 'ball' use the beam average above. Each entry: least 1/alpha over LIGO's uniform ceiling."""
    e, R = allowed(si.M, si.V), radius(si.M); up = ceiling(7.5e-10); d = si.d
    lit = lambda vol: 2*si.GN**2*si.N**(2/3)*si.M**2*si.T/(e*si.C**3*vol)   # footnote, exactly as printed
    return dict(nuclei=si.floor(si.points(si.SN), e)/up, any=factor(), ball=factor("ball"),
                v2022=si.two_blobs((2*R)**2*d, e)/up, v2024=lit(1e-15*d*d)/up,
                v2025_action=si.two_blobs(d**3, e)/up,
                v2025_tensor=lit(d**3)/up, v2025_scalar=lit(d**3)/up/4)


def next_run(mass=1e6, speed=25.):
    """1 MDa at 25 m/s with the same allowed loss as the 2025 run: the spread-cubed reading and the
    theorem, over LIGO's ceiling. Then the loss exponent at LIGO's ceiling in each."""
    M, e, up = mass*si.u, allowed(si.M, si.V), ceiling(7.5e-10); T = 2*si.L/speed
    return (si.two_blobs(si.d**3, e, mass=M, t=T)/up, per_alpha(M, speed)/e/up,
            si.two_blobs(si.d**3, 1., mass=M, t=T)/up, per_alpha(M, speed)/up)


def overlap_check(R=1., smax=26.):
    """Second method for the flight averages: brute-force sums on a grid for the ball."""
    s = np.linspace(0, smax, 200001); y = np.minimum(s/(2*R), 1)
    return np.trapezoid(1.5*y - .5*y**3, s)/smax, 1 - 3/8*2*R/smax, np.mean(s > 2*R), 1 - 2*R/smax


def blur(om25=7.5e-10):
    """Gaussian blur at which the uniform mean cluster just meets LIGO's ceiling."""
    e, up, R = allowed(si.M, si.V), ceiling(om25), radius(si.M)
    return brentq(lambda r: si.floor(si.ball(r, R=R), e)/up - 1, 1e-9, 1e-6)


def no_model(vis, err, masses, fastest):
    """Uses no model of the gratings' strength, only their spacing and an incoherent beam. The first harmonic of a non-negative signal has contrast
    2|S1|/S0 <= 2, so some cluster in the beam keeps at least (vis - 2 err)/2 of it. Returns the
    most loss allowed, the least loss the theorem gives at LIGO's ceiling for any cluster in the
    mass range up to the fastest speed, and their ratio."""
    m = np.linspace(*masses, 601)*si.u; most = -np.log((vis - 2*err)/2)
    least = min(per_alpha(x, fastest) for x in m)/ceiling(7.5e-10)
    return most, least, least/most


def step_by_step():
    """From the first version's 820 to the headline, one change at a time (mean cluster first)."""
    e, own, pub = allowed(si.M, si.V), ceiling(7.5e-10, False), ceiling(7.5e-10)
    f = lambda how, R, c: per_alpha(si.M, si.V, how=how, R=R)/e/c
    first = si.ligo(7.5e-10)[0]
    return [("first version: 4.0 nm ball, own LIGO ceiling", f("ball", 4e-9, first)),
            ("density 980 kg/m^3 (radius 4.1 nm)", f("ball", None, first)),
            ("LIGO ceiling as published in 2605.05375", f("ball", None, pub)),
            ("any mass, not just a ball", f("any", None, pub)),
            ("averaged over the beam", factor())]


def fast_tail():
    """The same check for the 2025 run, letting every cluster above a cut-off speed keep a full
    contrast of 2. Best cut-off. Speeds are a bell curve, 160 +/- 10 m/s."""
    from scipy.stats import norm
    best = 0
    for cut in np.arange(175., 200., 1.):
        free = norm.sf((cut - 160)/10); keep = (.04 - free)/(1 - free)
        if keep > 0:
            least = min(per_alpha(x*1e3*si.u, cut) for x in np.linspace(143, 197, 28))/ceiling(7.5e-10)
            best = max(best, least/-np.log(keep))
    return best


def all_missing(draws=6000, seed=5):
    """How much could the factor fall if the contrast expected with no loss is itself uncertain?
    Draws the experiment's inputs within their stated errors (powers, beam heights, polarisability,
    contrast 0.10 +/- 0.01) and blames ALL the missing contrast on gravity. Returns the 5% and 50%
    points. A draw whose expected contrast is below the measured one allows no loss: factor infinite."""
    r = np.random.default_rng(seed)
    M, v = np.meshgrid(np.linspace(143, 197, 13)*1e3*si.u, 160 + 10*np.linspace(-2.5, 2.5, 11), indexing="ij")
    w = np.exp(-((v - 160)/10)**2/2); k = per_alpha(M, v); out = []
    for _ in range(draws):
        n = r.normal(size=8)
        one, nil = fringe(M, v, (62e-3 + 2e-3*n[0], 15.2e-3 + .3e-3*n[1], 68e-3 + 2e-3*n[2]),
                          (620e-6 + 50e-6*n[3], 575e-6 + 50e-6*n[4], 575e-6 + 50e-6*n[5]), 4.5 + .5*n[6])
        A = w*one; left = (.10 + .01*n[7])/(2*abs(A.sum())/(w*nil).sum())
        if left >= 1: out.append(np.inf); continue
        la = brentq(lambda y: (A*np.exp(-k*np.exp(y))).sum()/A.sum() - left, np.log(1e55), np.log(1e75))
        out.append(1/np.exp(la)/ceiling(7.5e-10))
    return np.percentile(out, [5, 50], method="lower")


def other_spread():
    """Table rows if 'spread' meant our largest gap (107 nm) and not the grating period (133 nm):
    2022 volume, 2025 volume with the action's factors, 2025 rule as printed (two readings of D2),
    2024 rule."""
    v, x = window_rows(), si.d/si.SMAX
    return v["v2022"]*x, v["v2025_action"]*x**3, v["v2025_tensor"]*x**3, v["v2025_scalar"]*x**3, v["v2024"]*x**2


def counterexample(loss=.6):
    """Why Theorem 1 needs a condition on the start (first wording FALSE). A uniform ball carries a label
    that doesn't change its density, up on one path and down on the other, so the contrast starts at 0.
    One path's Hamiltonian then flips the label. Returns the contrast before and after, and the
    corrected ceiling (starting trace norm times the loss)."""
    from scipy.linalg import expm
    B = np.array([[0, 1], [0, 0]], complex)                       # |up><down|, scaled so that 1 is full contrast
    flip = expm(-.5j*np.pi*np.array([[0, 1], [1, 0]]))            # acts on the second path only
    after = np.exp(-loss)*B @ flip.conj().T
    return abs(np.trace(B)), abs(np.trace(after)), np.linalg.svd(B, compute_uv=False).sum()*np.exp(-loss)


def correlated_start(loss=.8):
    """Why 'the same state on both paths' isn't enough (second wording FALSE). Half the time prepare
    (path 1 + path 2) with the inside in 0, half the time (path 1 - path 2) with it in 1. The inside
    is the same even mixture on both paths, but the fringes cancel. Then path 1 flips the sign of
    state 1. The density is a uniform ball throughout. Returns the largest difference between the two
    inside states, the contrast before and after, and the ceiling from the starting trace norm."""
    plus, minus = np.array([1, 1])/2**.5, np.array([1, -1])/2**.5
    rho = .5*np.kron(np.outer(plus, plus), np.diag([1, 0])) + .5*np.kron(np.outer(minus, minus), np.diag([0, 1]))
    one, two, B = rho[:2, :2], rho[2:, 2:], rho[:2, 2:]            # inside given each path, and the block linking them
    after = np.diag([1, -1]) @ B*np.exp(-loss)
    return (abs(one - two).max(), 2*abs(np.trace(B)), 2*abs(np.trace(after)),
            2*np.linalg.svd(B, compute_uv=False).sum()*np.exp(-loss))


def internal_motion(n=5, seed=2, steps=60, dt=.02, shared=True):
    """Random test of the corrected theorem. n internal arrangements with random densities on 6 cells,
    time-dependent Hamiltonians that differ between the paths, copies overlapping for the first and last
    third of the flight. Returns |Tr B| and the trace norm at the end, each over its own ceiling."""
    from scipy.linalg import expm
    r = np.random.default_rng(seed); m = r.exponential(1, (n, 6))**2; m /= m.sum(1, keepdims=True)
    k = r.uniform(.5, 8); N = np.diag((m**2).sum(1)); V = 6       # M = 1, cells of unit volume
    herm = lambda: (lambda x: x + x.conj().T)(r.normal(size=(n, n)) + 1j*r.normal(size=(n, n)))*r.uniform(0, 5)
    h = [herm() for _ in range(4)]; A = r.normal(size=(n, n)) + 1j*r.normal(size=(n, n))
    B = A @ A.conj().T if shared else A
    norm = lambda x: np.linalg.svd(x, compute_uv=False).sum()
    t0, b0, apart = abs(np.trace(B)), norm(B), 0
    for i in range(steps):
        H1, H2 = h[0] + np.cos(.2*i)*h[1], h[2] + np.sin(.3*i)*h[3]
        if steps//3 <= i < 2*steps//3:
            B = expm((-1j*H1 - k*N)*dt) @ B @ expm((-1j*H2 - k*N)*dt).conj().T; apart += dt
        else:
            far = np.roll(m, r.integers(0, 6), axis=1)
            B = expm(-1j*H1*dt) @ (B*np.exp(-k*dt*((m[:, None] - far[None])**2).sum(2))) @ expm(1j*H2*dt)
    cap = np.exp(-2*k/V*apart)
    return abs(np.trace(B))/(t0*cap), norm(B)/(b0*cap)


def table():
    rows = cases()
    with open(os.path.join(HERE, "../bound.csv"), "w") as fh:
        w = csv.writer(fh); w.writerow(["case", "contradiction_factor"]); w.writerows((c, "%.0f" % f) for c, f in rows)
    with open(os.path.join(HERE, "../window.csv"), "w") as fh:
        w = csv.writer(fh); w.writerow(["reading", "noise needed / LIGO ceiling, uniform prior", "log-uniform prior"])
        w.writerows((c, "%.3g" % x, "%.3g" % (x*7.5/2.6)) for c, x in window_rows().items())
    return rows


def figure():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "mathtext.fontset": "dejavusans"})
    ink, teal, rust = "#173348", "#006B6B", "#A33F19"
    r = window_rows()
    rows = [("In the nuclei (3 fm)", r["nuclei"], r["nuclei"]),
            ("Anywhere inside the\ncluster (our bound)", r["any"], r["any"]),
            ("2024 rule: nucleus\n\u00d7 spread \u00d7 spread", r["v2024"], r["v2024"]),
            ("2022 volume: size\n\u00d7 size \u00d7 spread", r["v2022"], r["v2022"]),
            ("2025 rule as printed:\nspread cubed", r["v2025_scalar"], r["v2025_tensor"]),
            ("2025 volume, with\nthe action's factors", r["v2025_action"], r["v2025_action"])]
    fig, ax = plt.subplots(figsize=(6.5, 3.9), dpi=170)
    ax.axvspan(1e-5, 1, color=teal, alpha=.09, lw=0); ax.axvline(1, color=ink, lw=1.2)
    ax.axvline(2.6/7.5, color=ink, lw=1, ls=(0, (3, 2)))
    for i, (name, a, b) in enumerate(rows[::-1]):
        c = rust if a > 1 else teal
        ax.plot([a, 1e20], [i, i], color=c, lw=1.2, alpha=.3)
        if b > a: ax.plot([a, b], [i, i], color=c, lw=6, solid_capstyle="round")
        else: ax.plot(a, i, "o" if a <= 1 else "s", color=c, ms=7)
        e = int(np.floor(np.log10(b)))
        t = ("%.2f to %.2f" % (a, b)) if b > a else ("%.2f" % a if a < 1 else "%.0f" % (float("%.2g" % a)) if a < 1e4 else r"$%.0f\times10^{%d}$" % (a/10.**e, e))
        ax.text((b if a > 1 else .8)*2.2, i + .2, t, fontsize=9.5, color=ink)
    ax.text(2.5e-3, 5.62, "LIGO allows", ha="center", fontsize=9.5, color=ink); ax.text(1.5, 5.62, "LIGO forbids", fontsize=9.5, color=ink)
    ax.set_xscale("log"); ax.set_xlim(1e-5, 1e20); ax.set_ylim(-.5, 6)
    ax.set_yticks(range(6)); ax.set_yticklabels([x[0] for x in rows[::-1]], fontsize=9.5, color=ink)
    ax.set_xlabel("Least noise the fringes need, over the most LIGO allows", fontsize=9.5, color=ink)
    for k in ("top", "right", "left"): ax.spines[k].set_visible(False)
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=9, colors=ink)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "../paper/window.pdf"), metadata={"CreationDate": None}); fig.savefig(os.path.join(HERE, "../window.png")); plt.close(fig)


if __name__ == "__main__":
    print("radius %.3g nm, gap %.3g nm, allowed loss %.4f" % (radius(si.M)*1e9, si.SMAX*1e9, allowed(si.M, si.V)))
    print("LIGO ceilings, published formula:", ceiling(7.5e-10), ceiling(2.6e-10), " own:", ceiling(7.5e-10, False), ceiling(2.6e-10, False))
    for p in (5e-3, 10e-3, 15.2e-3, 25e-3, 50e-3):
        a = [fringe(m*1e3*si.u, v, (62e-3, p, 68e-3)) for m in np.linspace(143, 197, 9) for v in np.linspace(145, 175, 7)]
        print("G2 power %.1f mW: model visibility %.3f" % (p*1e3, 2*abs(sum(x[0] for x in a))/sum(x[1] for x in a)))
    for c, x in table(): print("%-58s %.0f" % (c, x))
    for c, x in window_rows().items(): print("%-14s needs/ceiling %.3g   ceiling/needs %.3g   log-uniform %.3g" % (c, x, 1/x, 2.6/7.5/x))
    print("next run:", next_run(), " blur (m), two priors:", blur(), blur(2.6e-10))
    print("overlap averages:", overlap_check())
    print("no model of grating strength (allowed, predicted, ratio): 2025 run", no_model(.10, .01, (143e3, 197e3), 180.))
    print("                                  0.4 to 1 MDa fringes", no_model(.66, .09, (4e5, 1e6), 170.))
    for c, x in step_by_step(): print("  %-50s %.0f" % (c, x))
    print("counterexample to the first wording: before, after, corrected ceiling:", counterexample())
    print("correlated start: difference, before, after, ceiling:", correlated_start())
    print("shared start, worst of 60:", max(internal_motion(seed=q) for q in range(60)))
    print("other starts, worst contrast over the old ceiling:", max(internal_motion(seed=q, shared=False)[0] for q in range(60)))
    print("fast tail let off:", fast_tail(), " all missing contrast blamed on gravity (5%, 50%):", all_missing())
    print("0.4 to 1.1 and 1.2 MDa:", no_model(.66, .09, (4e5, 1.1e6), 170.), no_model(.66, .09, (4e5, 1.2e6), 170.))
    print("spread = 107 nm:", other_spread())
    figure()
