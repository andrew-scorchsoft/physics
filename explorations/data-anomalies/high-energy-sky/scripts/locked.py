"""The four locked claims. Usage: python3 locked.py hidden   (run once; 'open' repeats the open half)"""
from tests import *

def proj_perm(E, y, unit, g, n=20000):
    """One-sided: component of mean(E*y) along a direction fixed in advance."""
    x = (E - E.mean(0)) @ unit; y = y - y.mean(); o = np.mean(x * y); s = [np.mean(x * g.permutation(y)) for _ in range(n)]
    return o, pval(o, s), o / np.std(s)

def L1(h):
    p, g = blaz(h), R("L1"); y = detrend(np.log(p["Variability_Index"]), np.log(p["Signif_Avg"]), p["PL_Index"])
    x = -ranks(abs(ecl(p["RAJ2000"], p["DEJ2000"])[1])); y = ranks(y); x = (x - x.mean()) / x.std(); y = (y - y.mean()) / y.std()
    o = np.mean(x * y); s = [np.mean(x * g.permutation(y)) for _ in range(20000)]
    return "rank correlation with ecliptic latitude", -o, len(y), pval(o, s), o / np.std(s)
def L2(h):
    a, g = sd(h), R("L2"); y = detrend(np.log(a["sd_energy"]), a["mjd"]); ph = np.arctan2(a["sd_northing"] - a["sd_northing"].mean(), a["sd_easting"] - a["sd_easting"].mean())
    o, p, z = proj_perm(2 * np.stack([np.cos(ph), np.sin(ph)], 1), y, np.array([np.cos(np.radians(-24.0)), np.sin(np.radians(-24.0))]), g); return "projected harmonic of log energy", o, len(y), p, z
def L3(h):
    c, g = one(h), R("L3"); x = c["dm_exc_ne2001"]; x = x[x > 0]; n = len(x); st = lambda x: 2 * np.mean(np.cos(2 * np.pi * x / 187.5 - np.radians(-117.6)))
    o = st(x); s = [st(g.choice(x, n) + g.normal(0, 100, n)) for _ in range(20000)]; return "projected harmonic", o, n, pval(o, s), (o - np.mean(s)) / np.std(s)
def L4(h):
    b, g = get(gbm, h), R("L4"); m = b["t90"] > 0; o, p, z = proj_perm(3 * vec(b["ra"], b["dec"])[m], np.log(b["t90"][m]), vec(239.0, -8.5), g); return "projected dipole in log duration", o, int(m.sum()), p, z

if __name__ == "__main__":
    h = sys.argv[1]; rows = []
    for k, fn in (("L1", L1), ("L2", L2), ("L3", L3), ("L4", L4)):
        st, o, n, p, z = fn(h); rows.append([k, h, st, n, f"{o:.4g}", f"{z:.2f}", f"{p:.4g}"]); print(*rows[-1])
    if h == "hidden":
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "HIDDEN.csv"), "x", newline="") as fh:  # refuses a second run
            w = csv.writer(fh, lineterminator="\n"); w.writerow(["lock", "half", "statistic", "n", "value", "sigma", "p"]); w.writerows(rows)
