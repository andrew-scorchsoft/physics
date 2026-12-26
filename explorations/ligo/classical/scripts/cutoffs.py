"""Allowed region, and which kinds of cut-off can save the theory.

D means 1/alpha in 2605.05375, the noise strength in the tensor waves."""
import csv, os
import numpy as np
from cosmo import *

HERE = os.path.dirname(os.path.abspath(__file__))
QA, QB = 1.28, 3.58              # 95% (delta chi^2 = 3.84) from fit.py, closures A and B
BETA = 369.82e3 / C              # Sun's speed through the microwave background / c
D_PACK = 2.7e-7                  # m, spread of the molecule used for the quoted floor
FLOOR_2011 = D_FLOOR_QUOTED * 2/3   # published 2011-molecule floor; alpha - beta >= (2/3) alpha
FLOOR_T = 2.18e-68               # 2025 sodium clusters, weakest reading (interference.py, spread^3)
D_NA = 133e-9                    # m, spread of the sodium clusters in that reading


def ligo(om25):
    """Omega(f) = D w^3 / (6 pi^2 H0^3) * int a dt H0, exact in the expanding background."""
    N, a = grid(); I = cumtrap(a/E(a), N)[-1]
    w = 2*np.pi*25
    return om25 * 6*np.pi**2 / (w/H0)**3 / I, I


def ell_min(D, qmax):
    return RH * (D/(18*np.pi**2*qmax))**(1/3)


def quoted_floor(M, N=430, tau=0.1, d=D_PACK):
    """Footnote formula of 2511.10738: tau = D2 c^3 V / (2 G^2 N^(2/3) M^2)."""
    return 2*GN**2*N**(2/3)*M**2*tau/(C**3*d**3)


def one_variable_kernels(D=FLOOR_T, k=1/D_NA, mu=0.1):
    """Energy today, over the critical density input per Hubble time (q), if the noise is
    D f with f decreasing and still equal to one at the scale the molecule tests.
    f(k): on-shell waves up to wavenumber k. f(w) in the cosmic frame: the lab moves at
    BETA, so a static pattern k has w = BETA k mu; mu = 0.1 leaves out 10% of directions."""
    return q_of(D, 1/k), q_of(D, 1/(BETA*k*mu))


def strain_psd(D):
    """One-sided strain PSD from Omega = 2 pi^2 f^3 S_h / (3 H0^2)."""
    lim, I = ligo(1.0)
    return 3*H0**2*(D/lim)/(2*np.pi**2*25**3)


def region(write=True):
    rows = []
    Dl, _ = ligo(2.6e-10); Du, _ = ligo(7.5e-10)
    for D in np.logspace(-72, -66, 25):
        rows.append(dict(D="%.3e" % D, ell_min_A_m="%.4g" % ell_min(D, QA), ell_min_B_m="%.4g" % ell_min(D, QB),
             allowed_by_LIGO=int(D < Du), allowed_by_matter_waves=int(D > FLOOR_T)))
    if write:
        with open(os.path.join(HERE, "../region.csv"), "w") as f:
            w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
    return Dl, Du


def figure():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, mute, blue, grey = "#0b0b0b", "#52514e", "#2a78d6", "#c9c8c2"
    Dl, Du = region(False)
    fig, ax = plt.subplots(figsize=(8, 5.2), dpi=160); fig.patch.set_facecolor("#fcfcfb"); ax.set_facecolor("#fcfcfb")
    x = np.logspace(-73, -65.5, 200)
    lo, hi = 1e-5, 1e8
    ax.fill_between(x, lo, ell_min(x, QB), color=grey, alpha=.55, lw=0)
    ax.axvspan(1e-73, FLOOR_T, color=grey, alpha=.55, lw=0); ax.axvspan(Du, x[-1], color=grey, alpha=.55, lw=0)
    s = (x > FLOOR_T) & (x < Du)
    ax.fill_between(x[s], ell_min(x[s], QB), hi, color=blue, alpha=.16, lw=0)
    ax.plot(x, ell_min(x, QA), color=blue, lw=2); ax.plot(x, ell_min(x, QB), color=blue, lw=2, ls=(0, (4, 2)))
    ax.plot([FLOOR_T]*2, [lo, hi], color=mute, lw=1.5); ax.plot([Du]*2, [lo, hi], color=mute, lw=1.5)
    ax.axhline(1e-3, color=mute, lw=1, ls=":")
    kw = dict(color=ink, fontsize=9)
    ax.text(1.3e-73, 1.4e-3, "1 mm", **kw)
    ax.text(FLOOR_T*.8, 3e5, "Sodium clusters, weakest\nreading: too little noise", ha="right", va="center", rotation=90, **kw)
    ax.text(Du*1.25, 3e5, "LIGO: too much noise", va="center", rotation=90, **kw)
    ax.text(3e-69, 8e-2, "Waves would outweigh the universe's\nenergy budget today", ha="center", **kw)
    ax.annotate("Left in the weakest\nreading only", (6e-68, 1e5), (3e-71, 1e5), arrowprops=dict(arrowstyle="-", color=mute, lw=.8), **kw)
    ax.annotate("waves add to energy", (2e-68, ell_min(2e-68, QA)), (3e-72, 3e3), arrowprops=dict(arrowstyle="-", color=mute, lw=.8), **kw)
    ax.annotate("waves add only pressure", (2e-70, ell_min(2e-70, QB)), (2e-70, 3), arrowprops=dict(arrowstyle="-", color=mute, lw=.8), **kw)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-73, 10**-65.5); ax.set_ylim(lo, hi)
    ax.set_xlabel("Noise strength in gravitational waves (1/alpha, no units)", color=ink)
    ax.set_ylabel("Cut-off length (metres)", color=ink)
    ax.set_title("The most generous reading: what's left", loc="left", color=ink, fontsize=12)
    for k in ("top", "right"): ax.spines[k].set_visible(False)
    ax.tick_params(colors=mute, labelsize=8); fig.tight_layout(); fig.savefig(os.path.join(HERE, "../region.png")); plt.close(fig)


if __name__ == "__main__":
    print("LIGO O1-O4c1, log-uniform and uniform prior:", region())
    print("int a dt * H0 =", ligo(1)[1], " paper's 1/(2H0) gives 0.5")
    print("floor formula, M=1.15e-24 and 1.15e-23 kg:", quoted_floor(1.15e-24), quoted_floor(1.15e-23))
    print("tensor floor", FLOOR_T, "ell_min there, A and B:", ell_min(FLOOR_T, QA), ell_min(FLOOR_T, QB))
    print("ell_min at 1e-71:", ell_min(1e-71, QA), ell_min(1e-71, QB), " at LIGO limit:", ell_min(ligo(7.5e-10)[0], QA), ell_min(ligo(7.5e-10)[0], QB))
    print("wave frequency at the cut-off, c/(2 pi ell), Hz:", C/2/np.pi/ell_min(FLOOR_T, QB))
    print("one-variable kernels, q for f(k) and f(omega); limit is about", QB, ":", one_variable_kernels())
    print("static pattern cut at (m), for ell =", ell_min(FLOOR_T, QB), ":", BETA*ell_min(FLOOR_T, QB))
    S = strain_psd(FLOOR_T); print("strain PSD at floor", S, "sqrt", S**.5, "; Omega(25 Hz) at floor", FLOOR_T/ligo(1)[0])
    figure()
