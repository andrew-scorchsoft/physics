"""Figure 1 of Gravity 11. Ordinary double precision. Run: python plots.py (a few seconds)"""
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

INK, TEAL, RUST, GREY = "#173348", "#007F7A", "#A33F19", "#8a979e"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})

def run(mu, stop=True, xmax=40):
    """Cloud with softness mu(ln rho_c/rho). State: v, u, D = ln(rho_c/rho), q, n. Stops where n = 0, the onset of instability."""
    def f(x, s):
        v, u, D, q, n = s; k = mu(D)
        return [v*(u-1), u*(3-u)-u*v*k, v*k, u*q+n, -4*u*q-(1+u)*n]
    e = lambda x, s: s[4]; e.terminal = stop
    v0 = 1e-8
    return solve_ivp(f, (0, xmax), [v0, 3-.6*v0, 0, 1, -3], events=e, rtol=1e-10, atol=1e-13, max_step=.02).y

if __name__ == "__main__":
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    iso = run(lambda D: 1); far = run(lambda D: 1, False, 13)
    ax.plot(far[0], far[1], color=GREY, lw=1, ls=(0, (4, 3))); ax.plot(iso[0], iso[1], color=TEAL, lw=2.2, zorder=3)
    print("critical cloud: v* =", iso[0, -1], "u =", iso[1, -1], "v_max =", far[0].max())
    for mu in (lambda D: 1.6, lambda D: 1 if D < .5 or D > .9 else 12, lambda D: 1 if D < 1.2 or D > 1.5 else 30, lambda D: 3):
        s = run(mu); print("unstable at v =", s[0, -1]); ax.plot(s[0], s[1], color=RUST, lw=1.6, zorder=2)
        ax.plot(s[0, -1], s[1, -1], "X", color=RUST, ms=8, mec="white", mew=1, zorder=4)
    v = iso[0, -1]; ax.plot(v, iso[1, -1], "o", ms=9, color=TEAL, mec="white", mew=1.5, zorder=5)
    ax.axvline(v, color=INK, lw=1, ls=(0, (4, 3))); ax.text(v+.03, 2.75, f"limit {v:.4f}", fontsize=9)
    ax.annotate("gas at one temperature", (iso[0, np.searchsorted(-iso[1], -2.3)], 2.3), (1.62, 2.55), fontsize=9, ha="center", arrowprops=dict(arrowstyle="-", color=GREY, lw=.8, shrinkB=4))
    ax.text(.62, .55, "softer or layered clouds,\nunstable at the crosses", fontsize=9)
    ax.set(xlim=(0, 3), ylim=(0, 3), xlabel=r"packing of the part inside, $v=Gm/rs^2$", ylabel=r"$u=4\pi r^3\rho/m$")
    fig.tight_layout(); fig.savefig("packing.pdf")
