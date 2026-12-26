"""What the 2025 sodium-cluster interference (2507.21211) says about the noise floor.

The action of 2605.05375 multiplies the matrix element between two paths by
    exp( -K a int dt int d^3x [m_1(x) - m_2(x)]^2 ),   K = 8 pi^2 G^2/c^3,   a = alpha - beta.
m_1 and m_2 are the mass densities of the two paths. For a rigid body moved by s the space
integral is 2[A(0) - A(s)], where A is the overlap of the density with a shifted copy.
In a Talbot-Lau interferometer the two paths behind the first fringe start together at the
first grating, are s_max = (h/Mv) L/d apart at the second, and meet at the third.

One number per convention: the floor on D = 1/alpha, with alpha <= 1.5 a (from alpha > 3 beta)."""
import csv, os
import numpy as np
from scipy.special import sici, spherical_jn
from scipy.optimize import brentq
from scipy.integrate import quad
from cosmo import GN, C
from cutoffs import ligo

HERE = os.path.dirname(os.path.abspath(__file__))
h, u, me, kB = 6.62607015e-34, 1.66053907e-27, 9.1093837e-31, 1.380649e-23
hbar = h/2/np.pi
K = 8*np.pi**2*GN**2/C**3
# 2507.21211: mean mass, speed, grating gap and period, cluster diameter "around 8 nm"
M, V, L, d, R = 172e3*u, 160., 0.983, 133e-9, 4e-9
T, SMAX = 2*L/V, h/(M*V)*L/d
MN, N = 22.98977*u, 172e3/22.98977
SN = 2.99e-15/np.sqrt(3)         # Na-23 nucleus as a Gaussian with rms radius about 3 fm
A0_BULK = M/(4/3*np.pi*R**3)*M   # A(0) for a uniform ball


def f(x):
    x = np.asarray(x, float); return 1 - sici(x)[0]/x


def loss_allowed(tau=2.84e15, width=10e-9):
    """Loss of the first fringe, as an exponent, at the paper's own 95% limit on extra
    decoherence (tau_m = 2.84e15 s at hbar/sigma_q = 10 nm, their equation for R_l)."""
    z = np.linspace(1e-6, 12, 100001); LT = M*V*d**2/h
    I = np.trapezoid(np.exp(-z*z/2)*spherical_jn(1, R/width*z)**2*f(d/width*L/LT*z), z)
    return 2*np.sqrt(2/np.pi)*(3*hbar*M/(R*hbar/width*me))**2*L/(V*tau)*I


def ball(smear=0., smax=SMAX, M=M, R=R):
    """Path average of A(0) - A(s) for a uniform ball, blurred by a Gaussian of width smear."""
    if smear == 0:
        g = lambda s: 1 if s > 2*R else .75*s/R - s**3/(16*R**3)
        return M**2/(4/3*np.pi*R**3)*quad(lambda y: g(y*smax), 0, 1, points=[min(1, 2*R/smax)])[0]
    k = np.linspace(1e-9, 12/smear if smear > .2*R else 60/R, 200001)
    mk = 3*spherical_jn(1, k*R)/(k*R)
    return M**2/(2*np.pi**2)*np.trapezoid(k**2*mk**2*np.exp(-(k*smear)**2)*f(k*smax), k)


def points(smear):
    """The same for N separate nuclei, each a Gaussian of width smear (self terms only)."""
    k = np.linspace(1e-9, 12/smear, 200001) if smear > 1e-9 else None
    if k is None: return N*MN**2/(4*np.pi*smear**2)**1.5*(1 - smear*np.sqrt(np.pi)/SMAX)
    return N*MN**2/(2*np.pi**2)*np.trapezoid(k**2*np.exp(-(k*smear)**2)*f(k*SMAX), k)


def zero_point(temp=77., theta=150.):
    """Debye model spread of one sodium atom along one axis, metres."""
    I = quad(lambda x: x/np.expm1(x), 0, theta/temp)[0]
    return np.sqrt(3*hbar**2/(MN*kB*theta)*(.25 + (temp/theta)**2*I))


def floor(overlap, eps, t=T):
    """Floor on D = 1/alpha from exp(-2 K a t overlap) > exp(-eps)."""
    return 2/3*2*K*t*overlap/eps


def two_blobs(vol, eps, mass=M, t=T):
    """The published wave-packet rule: both branches spread over a volume vol, never overlapping."""
    return floor(mass**2/vol, eps, t)


def as_printed(vol, eps, mass=M, t=T):
    """Footnote of 2511.10738 exactly as printed, D2 = 2 G^2 N^(2/3) M^2 tau/(c^3 V), with
    tau = t/eps. Its factor is 2 where the action of 2605.05375 gives 16 pi^2, and it has an
    N^(2/3) the action doesn't have. Times 2/3 as in floor()."""
    return 2/3*2*GN**2*N**(2/3)*mass**2*t/(eps*C**3*vol)


def conventions(eps=None):
    e = loss_allowed() if eps is None else eps
    return [
        ("Point nuclei (3 fm)", floor(points(SN), e)),
        ("Nuclei blurred by their own vibration (0.15 angstrom)", floor(points(np.hypot(SN, zero_point())), e)),
        ("Smooth ball the size of the cluster (8 nm)", floor(ball(), e)),
        ("2402.17844 formula: nucleus x spread^2", as_printed(1e-15*d*d, e)),
        ("2203.01982 volume: size^2 x spread", two_blobs((2*R)**2*d, e)),
        ("2511.10738 formula as printed: spread^3", as_printed(d**3, e)),
        ("2511.10738 volume, action's factors: spread^3", two_blobs(d**3, e)),
    ]


def next_cluster(mass=1e6*u, speed=25.):
    """Floor for the 1 MDa, 25 m/s run that 2507.21211 says its machine could do, if the same
    loss exponent is reached. Weakest convention, then the uniform ball at the same density."""
    e, t, r = loss_allowed(), 2*L/speed, R*(mass/M)**(1/3)
    return two_blobs(d**3, e, mass=mass, t=t), floor(ball(0, h/(mass*speed)*L/d, mass, r), e, t)


def running(D, decades=22):
    """Fractional change of 1/alpha over this many decades of scale, if it runs at the one-loop
    size of quadratic gravity with Standard Model matter (1403.4226, sys:RGG)."""
    return D*(133/10 + 12/5 + 45/20 + 4/60)/(4*np.pi)**2*decades*np.log(10)


# ---- blurring gravity itself: how long must the blur be? ----
def gamma_csl(D):
    """The theory's decoherence is that of the CSL collapse model with this strength
    (m^3/s, reference mass one atomic unit), whatever the blur."""
    return 2*u**2*K*(2/3)/D


def blur_from_sodium(D, eps):
    return brentq(lambda r: floor(ball(r), eps)/D - 1, 1e-9, 1e-6)


def blur_from_xrays(D, lim=3.7e-3):
    """XENONnT 2506.05507: lambda/r^2 < 3.7e-3 per s per m^2 (95%), lambda = gamma/(4 pi r^2)^1.5."""
    return (gamma_csl(D)/((4*np.pi)**1.5*lim))**.2


# ---- independent check: waves through a noisy potential ----
def simulate(E0=1.5, runs=1500, seed=1, periods=16, per=64, steps=48, radius=R/d):
    """Paraxial waves through three gratings, with a random potential that is white in time and
    has the overlap of two uniform balls as its spatial correlation. Lengths in grating periods.
    Returns the measured and predicted fall of the fringe, and the statistical error."""
    rng = np.random.default_rng(seed); n = periods*per
    x = np.arange(n)/per; k = 2*np.pi*np.fft.fftfreq(n, 1/per)
    q = L/(M*V*d**2/h)                              # gap over Talbot length
    hop = np.exp(-1j*q*k**2/(4*np.pi)/steps)        # one step of free flight
    s = np.minimum(x, periods - x); y = s/(2*radius)
    a = np.where(y < 1, 1 - 1.5*y + .5*y**3, 0)
    amp = np.sqrt(np.clip(np.fft.fft(a).real, 0, None)*n*E0/(2*steps))
    g1 = np.exp(-2*np.cos(np.pi*x)**2); g2 = np.exp(1j*1.2*np.cos(np.pi*x)**2)
    j = rng.integers(-n//8, n//8, runs)
    psi0 = np.exp(2j*np.pi*np.outer(j, x)/periods)*g1
    out = []
    for noisy in (False, True):
        psi = psi0.copy()
        for gap in (0, 1):
            for _ in range(steps):
                psi = np.fft.ifft(np.fft.fft(psi, axis=1)*hop, axis=1)
                if noisy:
                    w = rng.standard_normal((runs, n)) + 1j*rng.standard_normal((runs, n))
                    psi = psi*np.exp(1j*np.fft.ifft(w*amp, axis=1).real)
            if gap == 0: psi = psi*g2
        p = np.abs(psi)**2; out.append((p*np.cos(2*np.pi*x)).mean(1)/p.mean())
    ratio = out[1].mean()/out[0].mean()
    b = rng.integers(0, runs, (300, runs)); err = (out[1][b].mean(1)/out[0][b].mean(1)).std()
    g = lambda s_: 1 if s_ > 2*radius else 1.5*(s_/(2*radius)) - .5*(s_/(2*radius))**3
    want = np.exp(-E0*quad(lambda t: g(q*t), 0, 1, points=[min(1, 2*radius/q)])[0])
    return ratio, want, err


def figure():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, mute, blue, red = "#0b0b0b", "#52514e", "#2a78d6", "#b5402f"
    rows = conventions(); lo, hi = ligo(2.6e-10)[0], ligo(7.5e-10)[0]
    fig, ax = plt.subplots(figsize=(8.6, 4.4), dpi=160); fig.patch.set_facecolor("#fcfcfb"); ax.set_facecolor("#fcfcfb")
    for i, (name, D) in enumerate(rows[::-1]):
        shut = D > hi
        ax.plot([D, 1e-47], [i, i], color=red if shut else blue, lw=1.5, alpha=.35)
        ax.plot(D, i, "o", color=red if shut else blue, ms=7)
        ax.text(D*3, i + .17, r"$%.0f\times10^{%d}$" % (D/10**np.floor(np.log10(D)), np.floor(np.log10(D))), color=ink, fontsize=8)
    ax.axvspan(lo, hi, color=mute, alpha=.35, lw=0)
    ax.axvspan(1e-70, lo, color=blue, alpha=.08, lw=0)
    ax.text(lo/1.6, len(rows) - .45, "LIGO allows", ha="right", fontsize=9, color=ink)
    ax.text(hi*1.8, len(rows) - .45, "LIGO forbids", fontsize=9, color=ink)
    ax.set_xscale("log"); ax.set_xlim(1e-70, 1e-47); ax.set_ylim(-.6, len(rows) - .1)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=8.5, color=ink)
    ax.set_xlabel("Least noise the sodium clusters require (1/alpha, no units)", color=ink)
    ax.set_title("Where does the mass sit? Only the last two readings leave room", loc="left", fontsize=11.5, color=ink)
    for k in ("top", "right", "left"): ax.spines[k].set_visible(False)
    ax.tick_params(colors=mute, labelsize=8, left=False); ax.tick_params(axis="y", labelcolor=ink, labelsize=8.5)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "../window.png")); plt.close(fig)


def table(write=True):
    lo, hi = ligo(2.6e-10)[0], ligo(7.5e-10)[0]
    rows = [dict(convention=c, floor_on_D="%.2e" % D, LIGO_limit_over_floor_uniform="%.2e" % (hi/D),
                 LIGO_limit_over_floor_loguniform="%.2e" % (lo/D)) for c, D in conventions()]
    if write:
        with open(os.path.join(HERE, "../window.csv"), "w") as fh:
            w = csv.DictWriter(fh, rows[0]); w.writeheader(); w.writerows(rows)
    return rows, lo, hi


if __name__ == "__main__":
    e = loss_allowed(); print("path gap %.3g m, flight %.4g s, allowed loss exponent %.3f" % (SMAX, T, e))
    print("zero-point spread (m):", zero_point())
    rows, lo, hi = table()
    for r in rows: print(r)
    for D in (hi, lo):
        print("D = %.3g: CSL strength %.3g m^3/s, blur must exceed %.3g m (sodium), %.3g m (X-rays)" %
              (D, gamma_csl(D), blur_from_sodium(D, e), blur_from_xrays(D)))
    print("next cluster run, spread^3 and ball:", next_cluster())
    print("running over 22 decades changes D by a fraction", running(hi))
    print("two methods for the ball:", ball(), ball(1e-11))
    figure()
    for E0 in (.5, 1.5): print("simulation: E0", E0, "ratio, predicted, error", simulate(E0))
