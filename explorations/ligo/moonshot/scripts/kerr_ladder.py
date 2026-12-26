"""Delay, line spacing, line width and expected return for GW250114.

G = c = 1, times in units of the remnant mass unless a name ends in _ms.
Inputs that aren't ours, with the paper and place we read them:
  M_f = 67.93 Msun (detector frame), chi = 0.6725   arXiv:2610.12429, SM section I
  |R| < 0.059 at 90% for delays 12 to 300 ms         arXiv:2610.12429, eq. (7)
  LEVEL width/spacing = alpha_crit(chi)/alpha        arXiv:2007.13761, eq. (6)
Other published widths and the ladder's depth are in depth_map.py.
"""
import csv, os
import numpy as np

MSUN_S = 4.925490947e-6
M_F, CHI = 67.93, 0.6725
R90, WIN_MS = 0.059, (12.0, 300.0)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results")
ALPHAS = [("4 ln 2", 4*np.log(2)), ("4 ln 3", 4*np.log(3)), ("8 ln 2", 8*np.log(2)),
          ("4 pi", 4*np.pi), ("8 pi", 8*np.pi), ("32 pi", 32*np.pi)]


def kappa(chi):
    s = np.sqrt(1 - chi**2)
    return s / (2*(1 + s))


def omega_h(chi):
    return chi / (2*(1 + np.sqrt(1 - chi**2)))


def spacing(alpha, chi):
    """Line spacing: dM = kappa dA/(8 pi) + Omega dJ with dA = alpha, dJ fixed."""
    return alpha*kappa(chi)/(8*np.pi)


def delay(alpha, chi):
    return 2*np.pi/spacing(alpha, chi)


def alpha_crit(chi):
    return 0.0842 + 0.2605*chi**2 + 0.0320*np.exp(5.3422*chi**3)


def spacing_from_levels(alpha, chi, S=1e12):
    """Independent route: difference the exact level formula instead of using the first law."""
    from mpmath import mp, mpf, sqrt, pi
    mp.dps = 60
    # pick M so that A is of order S Planck areas
    chi = mpf(chi); al = mpf(alpha)
    M = sqrt(mpf(S)); A = 8*pi*M**2*(1 + sqrt(1 - chi**2)); J = chi*M**2
    mass = lambda A, J: sqrt(A/(16*pi) + 4*pi*J**2/A)
    return float(M*(mass(A + 2*al, J + 2) - mass(A + al, J + 2)))


def main():
    ms = M_F*MSUN_S*1e3
    rows = []
    for name, a in ALPHAS:
        T = delay(a, CHI); g = alpha_crit(CHI)/a
        # coherence decays at (G_i+G_f)/2 = G for two levels of equal width G; x2 is the
        # worst case allowed by Cauchy-Schwarz if the feeding term has the wrong sign
        rho, rho_worst = np.exp(-2*np.pi*g), np.exp(-4*np.pi*g)
        rows.append([name, round(a, 4), round(T, 2), round(T*ms, 2), round(g, 4),
                     round(rho, 3), round(rho_worst, 3), WIN_MS[0] <= T*ms <= WIN_MS[1]])
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "alpha_table.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["alpha", "value", "T_over_M", "T_ms", "level_width_over_spacing",
                    "return_amplitude", "return_amplitude_worst_case", "inside_published_window"])
        w.writerows(rows)
    T8 = delay(8*np.pi, CHI)*ms
    res = dict(
        M_ms=ms, kappa=kappa(CHI), Omega=omega_h(CHI),
        a_hi=8*np.pi*T8/WIN_MS[0], a_lo=8*np.pi*T8/WIN_MS[1],
        width_needed=np.log(1/R90)/(2*np.pi),
        a_width=2*np.pi*alpha_crit(CHI)/np.log(1/R90),
        a_width_worst=4*np.pi*alpha_crit(CHI)/np.log(1/R90), T8=T8)
    return rows, res


if __name__ == "__main__":
    rows, r = main()
    for x in rows: print(x)
    for k, v in r.items(): print(f"{k:15s} {v:.4f}")
    for a in (4*np.log(2), 8*np.pi):
        print("spacing, first law vs exact levels:", spacing(a, CHI), spacing_from_levels(a, CHI))
    # how the 8 pi delay moves with the remnant's mass and spin
    for m, c in ((66.9, .66), (67.93, .6725), (69.0, .69)):
        print("8 pi delay in ms at M, chi =", m, c, round(delay(8*np.pi, c)*m*MSUN_S*1e3, 3))
