"""Do Fundamental Plane distances fall as a galaxy looks bigger?

Uses only measured quantities (angle, magnitude, velocity dispersion, redshift) and a
listed distance modulus.  usage: python3 raw_test.py DATA_DIR
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from scipy.spatial import cKDTree
from common import *

rng = np.random.default_rng(1)


def fit(y, cols, z, nb=200):
    """Least squares on cols plus a cubic in log z; bootstrap errors."""
    lz = np.log10(z)
    lz = (lz - lz.mean()) / lz.std()
    A = np.c_[tuple(cols) + (np.ones(len(y)), lz, lz**2, lz**3)]
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    bs = []
    for _ in range(nb):
        k = rng.integers(0, len(y), len(y))
        bs.append(np.linalg.lstsq(A[k], y[k], rcond=None)[0])
    return b[: len(cols)], np.std(bs, 0)[: len(cols)], (y - A @ b).std()


def pairs(y, th, sb, s, z, tol=(0.02, 0.05, 0.02, 0.01)):
    """No fitted plane: near-twins in log z, surface brightness and log sigma, but different angle."""
    X = np.c_[np.log10(z) / tol[3], sb / tol[1], s / tol[2]]
    p = cKDTree(X).query_pairs(1.0, output_type="ndarray")
    dt = th[p[:, 0]] - th[p[:, 1]]
    dm = (y[p[:, 0]] - 5 * np.log10(z[p[:, 0]])) - (y[p[:, 1]] - 5 * np.log10(z[p[:, 1]]))
    k = abs(dt) > 0.05
    k &= dm != 0
    return k.sum(), (dt[k] * dm[k] < 0).mean(), np.sum(dt[k] * dm[k]) / np.sum(dt[k] ** 2)


def report(name, y, th, m, s, z):
    sb = m + 5 * th + 2.5 * np.log10(2 * np.pi)
    y0 = y - mu_z(z, z)
    b, e, sd = fit(y0, (th, sb, s), z)
    print(f"{name}  N={len(y)}")
    print(f"  fixed surface brightness: d(mu)/d(log angle) = {b[0]:+.3f} +- {e[0]:.3f}  (true FP: -5)"
          f"   d/d(log sigma) = {b[2]:+.2f} +- {e[2]:.2f} (true FP: +)   scatter {sd:.3f}")
    b2, e2, _ = fit(y0, (th, m, s), z)
    print(f"  fixed magnitude:          log angle {b2[0]:+.3f} +- {e2[0]:.3f}   magnitude {b2[1]:+.3f} +- {e2[1]:.3f}   log sigma {b2[2]:+.3f} +- {e2[2]:.3f}")
    b3, e3, _ = fit(y0, (th,), z)
    print(f"  fixed redshift only:      log angle {b3[0]:+.3f} +- {e3[0]:.3f}")
    n, f, sl = pairs(y, th, sb, s, z)
    print(f"  twin pairs: {n} pairs, the bigger one is listed nearer in {100*f:.1f}%, slope {sl:+.2f}")


if __name__ == "__main__":
    d = sys.argv[1]
    C, D = read_tsv(d + "/cf4.tsv"), read_sdss(d + "/SDSS_PV_public.dat")
    j = index_by(C["PGC"], D["PGC"])
    ok = (j >= 0)
    c, s = {k: v[j[ok]] for k, v in C.items()}, {k: v[ok] for k, v in D.items()}
    sep = 3600 * np.hypot((c["RAJ2000"] - s["RA"]) * np.cos(np.radians(s["Dec"])), c["DEJ2000"] - s["Dec"])
    dv = c["Vcmb"] - C_KMS * s["zcmb"]
    print(f"SLOAN match by PGC number: {ok.sum()} of {len(ok)}; separation median {np.median(sep):.2f}\" max {sep.max():.2f}\"; |dcz| max {abs(dv).max():.2f} km/s")

    th = np.log10(s["deVRad_r"] * np.sqrt(s["deVAB_r"]))
    m, sg, z = s["deVMag_r"] - s["extinction_r"], np.log10(s["SIGMA_STARS"]), s["zhelio"]
    report("Sloan, CF4 listed DMfp", c["DMfp"], th, m, sg, z)
    report("Sloan, catalogue's own eq (6)", mu_z(s["zcmb"], z) - 5 * s["logdist_corr"], th, m, sg, z)
    # definitions of radius and subsets
    for nm, t2 in (("major-axis radius", np.log10(s["deVRad_r"])),):
        report("Sloan listed, " + nm, c["DMfp"], t2, m, sg, z)
    for nm, k in (("z<0.05", z < 0.05), ("z>0.08", z > 0.08), ("ungrouped", s["NgroupT17"] == 1), ("groups of 10+", s["NgroupT17"] >= 10),
                  ("angle > 3 arcsec", th > np.log10(3)), ("m_r < 16", m < 16), ("round, b/a>0.8", s["deVAB_r"] > 0.8)):
        b, e, _ = fit((c["DMfp"] - mu_z(z, z))[k], (th[k], (m + 5 * th)[k], sg[k]), z[k], 50)
        print(f"    subset {nm:18s} N={k.sum():6d} log angle {b[0]:+.2f} +- {e[0]:.2f}")

    print("\nCATALOGUE'S OWN RATIO  (listed DMfp - mu(z)) against logdist")
    r = c["DMfp"] - mu_z(s["zcmb"], z)
    for e in ("logdist", "logdist_corr"):
        x = s[e]
        sl, i0 = np.polyfit(x, r, 1)
        print(f"  {e:13s} slope {sl:+.4f} intercept {i0:+.4f} corr {np.corrcoef(x, r)[0,1]:+.4f}; rms about -5: {np.std(r+5*x):.3f}, about +5: {np.std(r-5*x):.4f},"
              f" robust {1.4826*np.median(abs(r-5*x-np.median(r-5*x))):.4f}")
    # the sign of the ratio itself, from the raw plane
    b, e, _ = fit(s["logdist"], (th, m + 5 * th, sg), z)
    print(f"  logdist rises with angle: d(eta)/d(log angle) = {b[0]:+.3f} +- {e[0]:.3f} (larger ratio = looks bigger = nearer, as the README says)")

    print("\nCONTROL: 6dF Galaxy Survey, J band (Campbell+ 2014 photometry and dispersions)")
    F, S = read_tsv(d + "/J_MNRAS_443_1231_FPsample.tsv"), read_tsv(d + "/J_MNRAS_445_2677_table1.tsv")
    # this table gives right ascension in hours, although its header says degrees
    name = {n: k for k, n in enumerate(S["6dFGS"])}
    k6 = np.array([name.get(n, -1) for n in F["6dFGS"]])
    isS = index_by(D["PGC"], C["PGC"]) >= 0
    q = np.where(np.isfinite(C["DMfp"]) & ~isS)[0]
    t, n = cKDTree(sky(C["RAJ2000"][q], C["DEJ2000"][q])).query(sky(15 * F["RAJ2000"], F["DEJ2000"]))
    t = np.degrees(t) * 3600
    g = (k6 >= 0) & (t < 5) & (abs(C["Vcmb"][q[n]] - F["cz"]) < 300)
    f = {k: v[g] for k, v in F.items()}
    dm, eta = C["DMfp"][q[n[g]]], S["log(Dz/DH)"][k6[g]]
    z6 = f["cz"] / C_KMS
    report("6dF, CF4 listed DMfp", dm, f["Jlogr"], f["Jtot"], f["logVd"], z6)
    zg = np.where(np.isfinite(f["cz.gr"]), f["cz.gr"], f["cz"]) / C_KMS
    r6 = dm - mu_z(zg, zg)
    sl, i0 = np.polyfit(eta, r6, 1)
    print(f"  listed against the survey's own log(Dz/DH): slope {sl:+.3f}, corr {np.corrcoef(eta, r6)[0,1]:+.3f}")
