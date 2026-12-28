"""D164. Re-express published central values only. See OBS-CHECK.md for scope."""
from math import isclose, sqrt

# IAU 2015 B2 n. 4 and B3 p. 3. Kpc rounded to the precision needed here.
KPC_M = 3.085677581e19
GM_SUN = 1.3271244e20  # nominal, m^3/s^2


def sparc_boundary():
    # SPARC Table 2, UGC11557. Outermost radius first. Units kpc, km/s.
    radius, v, err = 10.56, 84.50, 6.70
    outer = [(10.56, 33.35, 79.10), (8.80, 35.45, 87.18)]  # no bulge
    assert 7.04 < 0.8 * radius <= min(r for r, _, _ in outer)
    vmax, best_r = max((sqrt(gas**2 + 0.5 * disc**2), r) for r, gas, disc in outer)
    print(f"UGC11557: max {vmax:.6f} km/s at {best_r:.2f} kpc,"
          f" margin {v-2*err-vmax:+.6f} km/s")


def lensing():
    # Mistele et al. arXiv:2406.09685, Table 1, all printed "All" rows.
    # log10(R/kpc), Vc in km/s ordered by increasing baryonic mass bin.
    rows = [
        (1.53, 117.6, 114.3, 167.3, 234.6),
        (1.66, 115.2, 148.8, 207.9, 219.0),
        (1.80, 129.5, 161.4, 204.2, 266.0),
        (1.93, 134.2, 164.4, 202.3, 267.8),
        (2.06, 137.7, 196.0, 211.5, 242.3),
    ]
    print("R/kpc  bin  Vc/(km/s)   g/(1e-11 m/s^2)   M_lens/(1e11 M_sun)")
    for log_r, *speeds in rows:
        r = 10**log_r * KPC_M
        for i, v in enumerate(speeds, 1):
            g = (1000 * v)**2 / r
            mass = g * r**2 / GM_SUN
            # Cross-check with G in kpc (km/s)^2 per solar mass.
            assert isclose(mass, v**2 * 10**log_r / 4.30092e-6, rel_tol=1e-6)
            print(f"{r/KPC_M:6.2f}  {i:3}  {v:9.1f}  {g*1e11:16.3f}  {mass/1e11:19.3f}")

    # Table 2, "All", same 50 kpc lower bound. Nested averages.
    short = (137.3, 182.1, 204.7, 260.2)
    long = (135.8, 175.3, 211.0, 259.4)
    print("Vflat(1000) - Vflat(300) in km/s:", *(f"{b-a:+.1f}" for a, b in zip(short, long)))


def cluster():
    # Sartoris et al. arXiv:1401.5800 Table 1. NFW O/C/T, Burkert O, Hernquist O.
    means = (0.00, 0.15, 0.08, -0.01, 0.06)
    width = max(means) - min(means)
    print(f"MACS 1206 mean w: model range {width:.2f}, half-range {width/2:.2f}")


def planck():
    # Planck 2018 VI Table 2, TT,TE,EE+lowE+lensing column.
    wb, wc, wm, h = 0.02237, 0.1200, 0.1430, 67.36 / 100
    print(f"wc/wb={wc/wb:.4f}, wb+wc={wb+wc:.5f}, wm-(wb+wc)={wm-(wb+wc):.5f}")
    print(f"Omega_b={wb/h**2:.5f}, Omega_c={wc/h**2:.5f}, Omega_m={wm/h**2:.5f}")


if __name__ == "__main__":
    sparc_boundary()
    lensing()
    cluster()
    planck()
