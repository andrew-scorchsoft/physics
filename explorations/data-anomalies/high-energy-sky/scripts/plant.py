"""Plant fake signals in copies of the open half and see which tests catch them; then scramble
and check they stay quiet. Prints and writes ../PLANTED.csv"""
import tests as t
from tests import *
rng = np.random.default_rng(7); base = {}

def fresh(fn, *a):
    k = (fn.__name__,) + a
    if k not in base: base[k] = get(fn, *a)
    t._c[k] = {x: v.copy() for x, v in base[k].items()}; return t._c[k]
def thin(d, w):
    m = rng.random(len(w)) < w / w.max()
    for k in d: d[k] = d[k][m]
def tri(p, a): return 1 + a * np.cos(p)

def pA01(s):
    d = fresh(auger, "SD1500", "open"); thin(d, np.nan_to_num(tri(np.radians(d["sd_ra"] - 100), s), nan=1))
def pA07(s):
    d = fresh(auger, "SD1500", "open"); d["sd_R"] = d["sd_R"] * np.exp(s * np.nan_to_num(np.cos(np.radians(d["sd_ra"] - 100))))
def pC01(s):
    d = fresh(chime, "open"); thin(d, tri(2 * np.pi * d["mjd"], s))
def pC03(s):
    d = fresh(chime, "open"); x = d["dm_exc_ne2001"]; m = rng.random(len(x)) < s; x[m] = np.maximum(1, np.round(x[m] / 187.5)) * 187.5
def pC05(s):
    d = fresh(chime, "open"); o = np.argsort(d["mjd"]); x = d["dm_exc_ne2001"]; dt = np.diff(d["mjd"][o])
    for i in np.where((dt < 1 / 24) & (dt > 0))[0]:
        if rng.random() < s: x[o[i + 1]] = x[o[i]]
def pF01(s):
    d = fresh(fgl, "open"); e = abs(ecl(d["RAJ2000"], d["DEJ2000"])[1]); d["Variability_Index"] = d["Variability_Index"] * np.where(e < 15, 1 + s, 1)
def pF04(s):
    d = fresh(fgl, "open"); v = vec(d["RAJ2000"], d["DEJ2000"]); j = cKDTree(fib(60)).query(v)[1]; d["Flux_History"] = d["Flux_History"] * np.exp(s * rng.normal(size=(60, 14))[j])
def pG04(s):
    d = fresh(gbm, "open"); d["t90"] = d["t90"] * np.exp(s * (vec(d["ra"], d["dec"]) @ vec(30, 40)))
def pG01(s):
    d = fresh(gbm, "open"); thin(d, 1 + s * (vec(d["ra"], d["dec"]) @ vec(30, 40)))
    for k in ("gsky", "gsims"): t._c.pop((k, "open"), None)
def pG06(s):
    d = fresh(gbm, "open"); n = len(d["ra"]); i = rng.choice(np.where(np.isfinite(d["ra_scx"]))[0], int(s), False)
    for k in list(d): d[k] = np.concatenate([d[k], d[k][i]])
    d["mjd"][n:] += rng.uniform(0.1, 25, len(i)); d["dec"][n:] += rng.normal(0, 1.5, len(i))
    for k in ("gsky", "gsims"): t._c.pop((k, "open"), None)
def pN04(s):
    d = fresh(icecube, "open"); p = get(fgl, "all"); k = np.where((p["CLASS1"] == "") & (abs(p["GLAT"]) > 10) & (p["DEJ2000"] > -4) & (p["DEJ2000"] < 69))[0]
    i = rng.choice(np.where((d["dec"] > -5) & (d["energy"] > 1000))[0], int(s), False); j = rng.choice(k, int(s)); d["ra"][i] = p["RAJ2000"][j] + rng.normal(0, .3, len(i)) / np.cos(np.radians(p["DEJ2000"][j])); d["dec"][i] = p["DEJ2000"][j] + rng.normal(0, .3, len(i))
P = [("A01", pA01, .08, "8% lopsided arrival rate", 5), ("A07", pA07, .02, "2% curvature change around the sky", 10), ("C01", pC01, .2, "20% day/night rate swing", 10),
     ("C03", pC03, .15, "15% of bursts moved to multiples of 187.5", 10), ("C05", pC05, .5, "half of close-in-time pairs share a distance", 10), ("F01", pF01, .3, "30% more variability within 15 deg of the ecliptic", 10),
     ("F04", pF04, .3, "30% shared yearly wobble in patches of sky", 5), ("G01", pG01, .25, "25% dipole", 5), ("G04", pG04, .4, "40% longer bursts on one side", 10), ("G06", pG06, 30, "30 repeats added", 5), ("N04", pN04, 600, "600 tracks moved onto sources", 3)]
def scramble(k):
    if k[0] == "A":
        d = fresh(auger, "SD1500", "open"); m = np.isfinite(d["sd_ra"]); q = {x: v[m] for x, v in d.items()}; d["sd_ra"][m] = ra_sims(q, rng, 1)[0]
    elif k[0] == "C":
        d = fresh(chime, "open"); u, i = np.unique(d["tns_name"].astype(str), return_inverse=True); q = rng.permutation(len(d["mjd"])); d["mjd"] = rng.uniform(58400, 60200, len(u))[i]; d["dm_exc_ne2001"] = np.maximum(d["dm_exc_ne2001"][q] + rng.normal(0, 100, len(q)), 1)
    elif k[0] == "F":
        d = fresh(fgl, "open"); q = rng.permutation(len(d["RAJ2000"])); d["RAJ2000"], d["DEJ2000"], d["GLAT"], d["GLON"] = (d[x][q] for x in ("RAJ2000", "DEJ2000", "GLAT", "GLON"))
    elif k == "G04":
        d = fresh(gbm, "open"); d["t90"] = rng.permutation(d["t90"])
    else: return False
    return True
out = []
for k, fn, s, words, n in P:
    ps = []
    for _ in range(n): fn(s); ps.append(T[k]("open")[-1])
    ps = np.array(ps); q = []
    for _ in range(20 if k[0] in "CFG" else 6):
        if not scramble(k): break
        q.append(T[k]("open")[-1])
    for key, v in base.items(): t._c[key] = v
    row = [k, words, n, int((ps < .05).sum()), int((ps < .00122).sum()), len(q), int((np.array(q) < .05).sum()) if q else ""]
    print(*row, sep=" | ", flush=True); out.append(row)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "PLANTED.csv"), "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n"); w.writerow(["test", "planted signal", "trials", "caught at p<0.05", "caught after correcting for 41 tests", "scrambled trials", "false alarms at p<0.05"]); w.writerows(out)
