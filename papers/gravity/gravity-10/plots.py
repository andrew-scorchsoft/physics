"""Figures 1 and 2 of Gravity 10. Ordinary double precision. Run: python plots.py (about 20 seconds)"""
import pathlib, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3]/"explorations/all-caps/scripts"))
from curve import cstar

INK, TEAL, RUST, GREY = "#173348", "#007F7A", "#A33F19", "#8a979e"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
G = 1.476625                               # G Msun/c^2 in km

# ---- Figure 1: the limit ----
S = np.concatenate([np.linspace(.01, .3, 16), np.linspace(.35, 1, 14)]); C = np.array([cstar(s)[0] for s in S])
fig, ax = plt.subplots(figsize=(6.6, 3.7))
ax.fill_between(S, C, .40, color=RUST, alpha=.09, lw=0); ax.plot(S, C, color=TEAL, lw=2)
lo, mid, hi = (2.073*G/r for r in (13.77, 12.49, 11.61))
ax.axhspan(lo, hi, color=GREY, alpha=.16, lw=0); ax.axhline(mid, color=INK, lw=1, ls=(0, (4, 3)))
sm = brentq(lambda s: cstar(s)[0]-mid, .1, .5); ax.plot([sm, sm], [0, mid], color=INK, lw=1, ls=(0, (4, 3)))
for s in (1/3, 1): ax.plot(s, cstar(s)[0], "o", ms=8, color=RUST, mec="white", mew=1.5, zorder=5, clip_on=False)
ax.annotate("proved before\n(G08)", (1/3, cstar(1/3)[0]), (.245, .315), ha="center", fontsize=9, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8, shrinkB=6))
ax.annotate("proved before\n(Maeda)", (1, cstar(1)[0]), (.955, .29), ha="center", fontsize=9, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8, shrinkB=6))
ax.text(.56, .355, "no stable star here", color=INK, fontsize=10); ax.text(.99, mid-.004, "PSR J0740+6620", ha="right", va="top", fontsize=9)
ax.text(sm+.012, .06, f"sound must reach at least\n{sm:.3f} of light's speed squared", fontsize=9)
ax.set(xlim=(0, 1), ylim=(0, .40), xlabel=r"cap on the squared speed of sound, $s$  (light = 1)", ylabel=r"compactness, $GM/Rc^2$")
fig.tight_layout(); fig.savefig("limit.pdf")
print("pulsar", lo, mid, hi, "minimum s", sm, "light rings at s =", brentq(lambda s: cstar(s)[0]-1/3, .6, .85))

# ---- Figure 2: the comparison ----
k0 = 3.0
def run(phi, k):                           # G08's equations from the centre; phi = p_c/(s eps_c); k(p/p_c) = softness
    th = phi/k0
    z0 = 1e-7
    def f(x, u):
        v, y, z, X = u; w = y+z; E = 1/(1-2*v); g = (v+y)*E; kk = k(y/(th*z0*np.exp(2*x)))   # p/p_c
        return [z-v, 2*y-w*g, 2*z-kk*w*g, -g*g-(4*v+2*y)*E+X*(3-g-w*E)+kk*X*(g-X)]
    a = lambda x, u: u[1]; a.terminal = True; b = lambda x, u: u[3]; b.terminal = True
    r = solve_ivp(f, (0, 40), [z0/3, th*z0, z0, 3/k(1.0)], events=(a, b), rtol=1e-9, atol=1e-13, max_step=.02)
    assert r.status == 1
    return r.y, "surface" if len(r.t_events[0]) else "unstable"
fig, ax = plt.subplots(figsize=(6.6, 3.9))
ends = []
for phi in (.1, .2, .3, .4, .5, .6, .7, .7922, .85, .9, .95):
    u, e = run(phi, lambda q: k0); crit = phi == .7922
    ax.plot(u[0], u[1]/u[0], color=TEAL if crit else GREY, lw=2 if crit else .9, zorder=3 if crit else 1)
    if e == "unstable": ax.plot(u[0][-1], u[1][-1]/u[0][-1], "x", color=GREY, ms=5, mew=1.2)
for phi, k in ((.7, 13.9), (.4, 5.0)):      # softness k while the pressure is between 0.5 and 0.4 of its central value, 3 elsewhere
    u, e = run(phi, lambda q: k0 if q > .5 or q < .4 else k); print("layered star", phi, e, "v =", u[0][-1])
    x0, y0 = u[0][-1], u[1][-1]/u[0][-1]
    ax.plot(u[0], u[1]/u[0], color=RUST, lw=2, zorder=4)
    ax.plot(x0, y0, "X" if e == "unstable" else "o", color=RUST, ms=9, mec="white", mew=1.2, zorder=5, clip_on=False)
    ax.annotate("softer star,\nunstable here" if e == "unstable" else "softer star,\nstays stable", (x0, y0), (x0+.045, y0+.13) if e == "unstable" else (x0-.03, .13), fontsize=9, ha="center", bbox=dict(fc="white", ec="none", pad=1),
                arrowprops=dict(arrowstyle="-", color=GREY, lw=.8, shrinkB=6))
c = cstar(1/3)[0]; ax.plot([c, c], [0, .06], color=INK, lw=1); ax.text(c+.004, .045, f"limit {c:.4f}", fontsize=9, va="center")
ax.set(xlim=(0, .32), ylim=(0, 1.0), xlabel=r"compactness of the part inside, $v=Gm/rc^2$", ylabel=r"pressure measure, $y/v=4\pi r^3p/mc^2$")
fig.tight_layout(); fig.savefig("compare.pdf")
