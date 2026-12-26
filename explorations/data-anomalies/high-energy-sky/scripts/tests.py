"""All the tests. Usage: python3 tests.py open            (every test, writes ../TESTS.csv)
                         python3 tests.py hidden G07 F05  (locked tests only, prints)
Each test returns: data, question, n, statistic name, value, how the null was made, p."""
from common import *
from scipy.spatial import cKDTree
import time as clock

T = {}
def test(fn):
    T[fn.__name__] = fn
    return fn

def R(name): return np.random.default_rng(int(hashlib.sha256(name.encode()).hexdigest()[:8], 16))

# ---------- shared pieces ----------
_c = {}
def get(fn, *a):
    k = (fn.__name__,) + a
    if k not in _c: _c[k] = fn(*a)
    return _c[k]

def sd(half, emin=2.5, emax=1e9):
    a = get(auger, "SD1500", half)
    m = (a["sd_energy"] >= emin) & (a["sd_energy"] < emax) & (a["sd_theta"] < 60) & np.isfinite(a["sd_ra"])
    return {k: v[m] for k, v in a.items()}

def exposure_times(rng, shape):
    """Random times drawn in proportion to Auger's published running exposure."""
    x = get(csvtab, "auger/auxiliary/sd1500exposure.csv"); t, e = num(x["gpstime"]), num(x["sd_exposure"])
    return GPS0 + np.interp(rng.random(shape) * e[-1], e, t) / 86400

def ra_sims(a, rng, n):
    """Keep each shower's hour angle and declination, redraw its time from the exposure."""
    h = a["sd_ra"] - gmst(a["mjd"])
    return [(h + gmst(exposure_times(rng, len(h)))) % 360 for _ in range(n)]

def shape_resid(a):
    """Shower-front curvature with its average dependence on angle, energy, station count,
    time and season taken out."""
    m = (a["sd_R"] > 0) & (a["sd_dR"] > 0) & (a["sd_nbstat"] >= 5)
    a = {k: v[m] for k, v in a.items()}
    y = detrend(np.log(a["sd_R"]), a["sd_theta"], np.log(a["sd_energy"]), a["sd_nbstat"], a["mjd"], a["mjd"] % 365.25)
    s = 1.48 * np.median(abs(y)); return a, np.clip(y, -3 * s, 3 * s)

def perm_harm(ph, y, rng, n=2000, strata=None):
    """First harmonic of y around the circle, against shuffles of y."""
    e = np.exp(1j * np.radians(ph)); e = e - e.mean(); y = y - y.mean()
    o = 2 * abs(np.mean(e * y)); s = []
    for _ in range(n): s.append(2 * abs(np.mean(e * y[shuffle(rng, len(y), strata)])))
    return o, pval(o, s)

def shuffle(rng, n, strata=None):
    if strata is None: return rng.permutation(n)
    o1 = np.lexsort((rng.random(n), strata)); o0 = np.lexsort((np.arange(n), strata))
    p = np.empty(n, int); p[o0] = o1; return p

def dipole_perm(v, y, rng, n=2000, strata=None):
    y = y - y.mean(); vc = v - v.mean(0)
    o = np.linalg.norm(3 * (vc * y[:, None]).mean(0))
    s = [np.linalg.norm(3 * (vc * y[shuffle(rng, len(y), strata)][:, None]).mean(0)) for _ in range(n)]
    return o, pval(o, s)

def qbin(x, n): return np.searchsorted(np.quantile(x, np.linspace(0, 1, n + 1)[1:-1]), x)

def weekday(mjd): return (np.floor(mjd).astype(int) + 2) % 7  # 0 = Monday

def pairs_sky(v1, v2, deg): return cKDTree(v1).query_ball_tree(cKDTree(v2), 2 * np.sin(np.radians(deg) / 2))

def one(half): return first_sub(get(chime, half))

# ---------- Auger ----------
@test
def A01(h):
    a, g = sd(h, 2.5, 8), R("A01"); o = harm(a["sd_ra"]); p = pval(o, [harm(x) for x in ra_sims(a, g, 2000)])
    return "Auger SD1500", "Are 2.5-8 EeV cosmic rays lopsided in right ascension?", len(a["mjd"]), "first-harmonic amplitude", o, "times redrawn from exposure", p
@test
def A02(h):
    a, g = sd(h, 8), R("A02"); o = harm(a["sd_ra"]); p = pval(o, [harm(x) for x in ra_sims(a, g, 2000)])
    return "Auger SD1500", "Same above 8 EeV (a known 5-6% effect)", len(a["mjd"]), "first-harmonic amplitude", o, "times redrawn from exposure", p
@test
def A03(h):
    a, g = sd(h), R("A03"); s = lambda x: sum(harm(x, k)**2 for k in (2, 3, 4))**.5; o = s(a["sd_ra"])
    return "Auger SD1500", "Any finer right-ascension pattern (2nd to 4th harmonics)?", len(a["mjd"]), "combined amplitude", o, "times redrawn from exposure", pval(o, [s(x) for x in ra_sims(a, g, 1500)])
@test
def A04(h):
    a, g = sd(h), R("A04"); o = harm(a["mjd"] * 360); n = len(a["mjd"])
    return "Auger SD1500", "Does the shower rate follow the solar day?", n, "first-harmonic amplitude", o, "times redrawn from exposure", pval(o, [harm(exposure_times(g, n) * 360) for _ in range(2000)])
@test
def A05(h):
    a, g = sd(h), R("A05"); n = len(a["mjd"])
    s = lambda t: np.hypot(harm(gmst(t) - moon(t)[0], 1), harm(gmst(t) - moon(t)[0], 2)); o = s(a["mjd"])
    return "Auger SD1500", "Does the shower rate follow the Moon's position overhead?", n, "1st+2nd harmonic of lunar hour angle", o, "times redrawn from exposure", pval(o, [s(exposure_times(g, n)) for _ in range(2000)])
@test
def A06(h):
    a, g = sd(h), R("A06"); n = len(a["mjd"]); e = np.bincount(weekday(exposure_times(g, 400000)), minlength=7) / 4e5 * n
    s = lambda t: np.sum((np.bincount(weekday(t), minlength=7) - e)**2 / e); o = s(a["mjd"])
    return "Auger SD1500", "Does the shower rate depend on the day of the week?", n, "chi-squared, 7 days", o, "times redrawn from exposure", pval(o, [s(exposure_times(g, n)) for _ in range(2000)])
@test
def A07(h):
    a, y = shape_resid(sd(h)); o, p = perm_harm(a["sd_ra"], y, R("A07"))
    return "Auger SD1500", "Does shower-front curvature change around the sky (right ascension)?", len(y), "first harmonic of curvature residual", o, "residuals shuffled between showers", p
@test
def A08(h):
    a, y = shape_resid(sd(h)); b = abs(gal(a["sd_ra"], a["sd_dec"])[1]) < 30; g = R("A08"); st = qbin(a["sd_dec"], 20)
    d = lambda y: y[b].mean() - y[~b].mean(); o = d(y); s = np.array([d(y[shuffle(g, len(y), st)]) for _ in range(2000)])
    return "Auger SD1500", "Does curvature differ near the Milky Way's plane (|b|<30)?", len(y), "difference in mean log curvature", o, "shuffled within declination bands", pval(abs(o), abs(s))
@test
def A09(h):
    a = get(auger, "SD1500", h); m = (a["fd_hdXmaxEye"] == 1) & (a["fd_totalEnergy"] > 0) & np.isfinite(a["fd_xmax"]); a = {k: v[m] for k, v in a.items()}
    y = detrend(a["fd_xmax"], a["fd_totalEnergy"], bins=10); b = abs(gal(a["fd_ra"], a["fd_dec"])[1]) < 30; g = R("A09"); st = qbin(a["fd_dec"], 10)
    d = lambda y: y[b].mean() - y[~b].mean(); o = d(y); s = np.array([d(y[shuffle(g, len(y), st)]) for _ in range(2000)])
    return "Auger hybrid", "Does shower depth (Xmax) differ near the Milky Way's plane?", len(y), "difference in mean depth, g/cm2", o, "shuffled within declination bands", pval(abs(o), abs(s))
@test
def A10(h):
    a, g = sd(h), R("A10"); n = len(a["mjd"]); H = a["sd_ra"] - gmst(a["mjd"])
    def s(t, H, d):
        i = np.argsort(t); v = vec((H + gmst(t))[i] % 360, d[i]); t = t[i]; c = 0
        for k in range(1, 40):
            dt = t[k:] - t[:-k]; m = dt < 1
            if not m.any(): break
            c += np.sum((v[k:][m] * v[:-k][m]).sum(-1) > np.cos(np.radians(10)))
        return c
    o = s(a["mjd"], H, a["sd_dec"]); sim = []
    for _ in range(1000):
        q = g.permutation(n); sim.append(s(exposure_times(g, n), H[q], a["sd_dec"][q]))
    return "Auger SD1500", "Do showers come in pairs, within a day and 10 degrees?", n, "number of close pairs", o, f"times redrawn, directions shuffled (mean {np.mean(sim):.1f})", pval(o, sim)
@test
def A11(h):
    a, g = sd(h), R("A11"); y = detrend(np.log(a["sd_energy"]), a["mjd"]); ph = np.degrees(np.arctan2(a["sd_northing"] - a["sd_northing"].mean(), a["sd_easting"] - a["sd_easting"].mean()))
    o, p = perm_harm(ph, y, g)
    return "Auger SD1500", "Does shower energy depend on where in the array it lands?", len(y), "first harmonic of log energy around array centre", o, "energies shuffled", p
def scaler_lines(h):
    t = get(csvtab, "auger/scalers/scalers.csv"); tm, r, fr = num(t["time"]), num(t["rateCorr"]), num(t["arrayFraction"])
    m = np.isfinite(r) & (r > 0) & (fr > 90); tm, r = tm[m], r[m]; mjd = tm / 86400 + (GPS0 if tm[0] < 9e8 else 40587)
    wk = np.floor(mjd / 14).astype(int); keep = {w: is_open(f"scaler{w}") for w in np.unique(wk)}
    k = np.array([keep[w] for w in wk]); k = k if h == "open" else ~k if h == "hidden" else k | True
    mjd, r = mjd[k], r[k]; day = np.floor(mjd).astype(int); _, inv, c = np.unique(day, return_inverse=True, return_counts=True)
    y = r / (np.bincount(inv, r) / c)[inv] - 1; ok = (abs(y) < 0.05) & (c[inv] > 90); return mjd[ok], y[ok]
@test
def A12(h):
    x, y = scaler_lines(h); month = np.floor(x % 365.25 / 30.4375).astype(int); hr = np.floor(x * 24 % 24).astype(int); c = month * 24 + hr
    y = y - (np.bincount(c, y, 288) / np.maximum(np.bincount(c, minlength=288), 1))[c]
    amp = lambda f: 2 * abs(np.mean(y * np.exp(-2j * np.pi * f * x))); f0 = 2 / 1.0350501
    o = amp(f0); s = [amp(f0 + d) for d in np.concatenate([np.linspace(-.03, -.008, 100), np.linspace(.008, .03, 100)])]
    return "Auger scalers", "Is there a lunar tide (12.42 h) in the low-energy particle rate?", len(y), "fractional amplitude", o, "neighbouring frequencies", pval(o, s)

# ---------- CHIME ----------
@test
def C01(h):
    c, g = one(h), R("C01"); n = len(c["mjd"]); o = harm(c["mjd"] * 360)
    return "CHIME one-off bursts", "Does the burst rate follow the solar day?", n, "first-harmonic amplitude", o, "uniform times", pval(o, [harm(g.random(n) * 360) for _ in range(5000)])
def dmres(c):
    return detrend(np.log(np.maximum(c["dm_exc_ne2001"], 1)), abs(c["gb"]), c["dec"], c["bonsai_snr"])
@test
def C02(h):
    c = one(h); y = dmres(c); o, p = perm_harm(c["ra"], y, R("C02"))
    return "CHIME one-off bursts", "Does distance (dispersion beyond the Milky Way) vary with right ascension?", len(y), "first harmonic of log excess dispersion", o, "shuffled between bursts", p
@test
def C03(h):
    c, g = one(h), R("C03"); x = c["dm_exc_ne2001"]; x = x[x > 0]; n = len(x); o = harm(x / 187.5 * 360)
    return "CHIME one-off bursts", "Do dispersions cluster at multiples of 187.5 (a 2015 claim)?", n, "first-harmonic amplitude", o, "smoothed resampling (kernel 100 pc/cm3)", pval(o, [harm((g.choice(x, n) + g.normal(0, 100, n)) / 187.5 * 360) for _ in range(5000)])
@test
def C04(h):
    c, g = one(h), R("C04"); y = dmres(c); v = vec(c["ra"], c["dec"]); P = cKDTree(v).query_pairs(2 * np.sin(np.radians(1.5)), output_type="ndarray"); st = qbin(c["dec"], 6)
    s = lambda y: -np.mean(abs(y[P[:, 0]] - y[P[:, 1]])); o = s(y)
    return "CHIME one-off bursts", "Do bursts within 3 degrees on the sky have similar distances?", len(P), "minus mean difference in log excess dispersion", o, "shuffled within declination bands", pval(o, [s(y[shuffle(g, len(y), st)]) for _ in range(2000)])
@test
def C05(h):
    c, g = one(h), R("C05"); i = np.argsort(c["mjd"]); t = c["mjd"][i]; y = dmres(c)[i]; m = np.diff(t) < 1 / 24.
    s = lambda y: -np.mean(abs(np.diff(y))[m]); o = s(y)
    return "CHIME one-off bursts", "Do bursts arriving within an hour of each other have similar distances?", int(m.sum()), "minus mean difference in log excess dispersion", o, "shuffled between bursts", pval(o, [s(g.permutation(y)) for _ in range(5000)])
@test
def C06(h):
    c, g = one(h), R("C06"); y, x = ranks(dmres(c)), ranks(c["mjd"]); o = np.corrcoef(x, y)[0, 1]
    return "CHIME one-off bursts", "Did typical distance drift over the five years?", len(y), "rank correlation with date", o, "shuffled between bursts", pval(abs(o), [abs(np.corrcoef(x, g.permutation(y))[0, 1]) for _ in range(3000)])
@test
def C07(h):
    c, g = one(h), R("C07"); ph = (c["mjd_400"] * 86400 % 1) * 360; n = len(ph); s = lambda p: sum(harm(p, k)**2 for k in range(1, 6))**.5; o = s(ph)
    return "CHIME one-off bursts", "Do bursts favour any part of the clock second?", n, "harmonics 1 to 5 of phase in 1 s", o, "uniform phases", pval(o, [s(g.random(n) * 360) for _ in range(5000)])
@test
def C08(h):
    c, g = get(chime, h), R("C08"); L = []
    for nm in np.unique(c["tns_name"].astype(str)):
        t = np.sort(c["mjd_400"][c["tns_name"] == nm]) * 86400
        t = t[np.isfinite(t)]
        if len(t) >= 4 and np.all(np.diff(t) > 1e-6): L.append((t - t[0]) / (t[-1] - t[0]))
    s = lambda t: np.std(np.diff(t)); o = -np.mean([s(t) for t in L])
    sim = [-np.mean([s(np.concatenate([[0], np.sort(g.random(len(t) - 2)), [1]])) for t in L]) for _ in range(3000)]
    return "CHIME multi-part bursts", "Are the parts of a burst (4 or more) evenly spaced?", len(L), "minus scatter of spacing", o, "parts placed at random", pval(o, sim)
@test
def C09(h):
    c, g = one(h), R("C09"); sr, sdc = sun(c["mjd"]); e = (vec(c["ra"], c["dec"]) * vec(sr, sdc)).sum(-1); y = ranks(dmres(c)); x = ranks(e); o = np.corrcoef(x, y)[0, 1]
    return "CHIME one-off bursts", "Does excess dispersion depend on angle from the Sun?", len(y), "rank correlation", o, "shuffled between bursts", pval(abs(o), [abs(np.corrcoef(x, g.permutation(y))[0, 1]) for _ in range(3000)])

# ---------- Fermi 4FGL ----------
def blaz(h):
    p = get(fgl, h); c = np.char.lower(p["CLASS1"]); m = np.isin(c, ["bll", "fsrq", "bcu"]) & (abs(p["GLAT"]) > 10); p = {k: v[m] for k, v in p.items()}; p["c"] = c[m]; return p
@test
def F01(h):
    p, g = blaz(h), R("F01"); y = detrend(np.log(p["Variability_Index"]), np.log(p["Signif_Avg"]), p["PL_Index"]); x = ranks(abs(ecl(p["RAJ2000"], p["DEJ2000"])[1])); y = ranks(y); o = np.corrcoef(x, y)[0, 1]
    return "Fermi 4FGL-DR4 blazars", "Do blazars near the Sun's path look more variable?", len(y), "rank correlation with ecliptic latitude", o, "shuffled between sources", pval(abs(o), [abs(np.corrcoef(x, g.permutation(y))[0, 1]) for _ in range(3000)])
@test
def F02(h):
    p, g = blaz(h), R("F02"); y = detrend(p["PL_Index"], np.log(p["Signif_Avg"]), abs(p["GLAT"])); 
    for c in np.unique(p["c"]): y[p["c"] == c] -= y[p["c"] == c].mean()
    o, q = dipole_perm(vec(p["RAJ2000"], p["DEJ2000"]), y, g, 3000, np.unique(p["c"], return_inverse=True)[1])
    return "Fermi 4FGL-DR4 blazars", "Does the blazar spectrum change across the sky (dipole)?", len(y), "dipole in spectral index", o, "shuffled within blazar class", q
def hist(p):
    f, e = p["Flux_History"], np.nanmean(abs(p["Unc_Flux_History"].reshape(len(p["Flux_History"]), 14, 2)), -1); return f, e
@test
def F03(h):
    p, g = get(fgl, h), R("F03"); m = np.isin(np.char.lower(p["CLASS1"]), ["psr", "msp"]) & (p["Signif_Avg"] > 15); f, e = hist({k: v[m] for k, v in p.items()})
    z = (f / f.mean(1, keepdims=True) - 1); w = 1 / np.maximum(np.nanmean((e / f.mean(1, keepdims=True))**2, 1), 4e-4); ok = np.isfinite(z).all(1) & np.isfinite(w); z, w = z[ok], w[ok]
    s = lambda z: np.sum((np.sum(z * w[:, None], 0) / w.sum())**2)**.5; o = s(z)
    return "Fermi 4FGL-DR4 pulsars", "Do supposedly steady pulsars brighten and fade together, year by year?", int(ok.sum()), "size of the common yearly wobble", o, "years shuffled for each pulsar", pval(o, [s(g.permuted(z, axis=1)) for _ in range(3000)])
@test
def F04(h):
    p, g = blaz(h), R("F04"); m = p["Variability_Index"] > 27.7; p = {k: v[m] for k, v in p.items()}; f, _ = hist(p); z = np.array([ranks(x) for x in f]); z = (z - z.mean(1, keepdims=True)) / z.std(1, keepdims=True); z = z - z.mean(0)
    v = vec(p["RAJ2000"], p["DEJ2000"]); C = z @ z.T / 14; ang = np.degrees(np.arccos(np.clip(v @ v.T, -1, 1))); M = (ang > 5) & (ang < 20); s = lambda C: C[M].mean(); o = s(C); sim = []
    for _ in range(1000):
        q = g.permutation(len(z)); sim.append(s(C[np.ix_(q, q)]))
    return "Fermi 4FGL-DR4 variable blazars", "Do unrelated blazars 5-20 degrees apart flare in the same years?", int(M.sum() // 2), "mean yearly correlation", o, "sky positions shuffled", pval(o, sim)
@test
def F05(h):
    p, g = get(fgl, h), R("F05"); m = (abs(p["GLAT"]) > 10) & np.isfinite(p["Conf_95_PosAng"]) & (p["Conf_95_SemiMajor"] / p["Conf_95_SemiMinor"] > 1.1); p = {k: v[m] for k, v in p.items()}; n = m.sum()
    o = harm(2 * p["Conf_95_PosAng"])
    return "Fermi 4FGL-DR4", "Do the position-error ellipses point the same way?", int(n), "second-harmonic amplitude of ellipse angle", o, "random angles", pval(o, [harm(g.random(n) * 360) for _ in range(5000)])
@test
def F06(h):
    p, g = get(fgl, h), R("F06"); m = (p["CLASS1"] == "") & (abs(p["GLAT"]) > 10); r, d, b = p["RAJ2000"][m], p["DEJ2000"][m], p["GLAT"][m]; l = p["GLON"][m]
    s = lambda l, b: len(cKDTree(vec(l, b)).query_pairs(2 * np.sin(np.radians(1)))); o = s(l, b)
    sim = [s((l + g.normal(0, 20, len(l))) % 360, b) for _ in range(1000)]
    return "Fermi 4FGL-DR4 unidentified", "Do unidentified sources clump, within 2 degrees?", int(m.sum()), "number of close pairs", o, f"longitudes smeared by 20 degrees (mean {np.mean(sim):.1f})", pval(o, sim)

# ---------- Fermi GBM and BATSE ----------
def gsky(h):
    b = get(gbm, h); m = np.isfinite(b["ra_scx"] + b["ra_scz"] + b["geo_lat"] + b["geo_long"])
    m &= abs((vec(b["ra_scz"], b["dec_scz"]) * vec(b["ra_scx"], b["dec_scx"])).sum(-1)) < 0.02  # drop 15 with placeholder axes
    b = {k: v[m] for k, v in b.items()}
    z = vec(b["ra_scz"], b["dec_scz"]); x = vec(b["ra_scx"], b["dec_scx"]); x -= (x * z).sum(-1)[:, None] * z; x /= np.linalg.norm(x, axis=1)[:, None]; A = np.stack([x, np.cross(z, x), z], 1)
    v = vec(b["ra"], b["dec"]); return b, v, A, vec(gmst(b["mjd"]) + b["geo_long"], b["geo_lat"])
def gscr(v, A, E, rng, n):
    """Swap where bursts landed in the detector between different spacecraft pointings,
    and refuse positions hidden behind the Earth."""
    loc = np.einsum("nij,nj->ni", A, v); out = []
    for _ in range(n):
        q = rng.permutation(len(v)); w = np.einsum("nji,nj->ni", A, loc[q])
        for _ in range(60):
            bad = np.where(-(w * E).sum(-1) > np.cos(np.radians(67)))[0]
            if len(bad) == 0: break
            w[bad] = np.einsum("nji,nj->ni", A[bad], loc[rng.integers(0, len(v), len(bad))])
        out.append(w)
    return out
def gsims(h):
    b, v, A, E = get(gsky, h); return gscr(v, A, E, R("gsims"), 1000)
@test
def G01(h):
    b, v, A, E = get(gsky, h); S = get(gsims, h); m0 = np.mean([w.mean(0) for w in S], 0); s = lambda w: np.linalg.norm(w.mean(0) - m0) * 3; o = s(v)
    return "Fermi GBM bursts", "Are gamma-ray bursts lopsided on the sky?", len(v), "dipole", o, "detector and pointing directions reshuffled, Earth blocked", pval(o, [s(w) for w in S])
@test
def G02(h):
    b, v, A, E = get(gsky, h); S = get(gsims, h); q = lambda w: w.T @ w / len(w); m0 = np.mean([q(w) for w in S], 0); s = lambda w: np.linalg.norm(q(w) - m0); o = s(v)
    return "Fermi GBM bursts", "Is there a two-lobed (quadrupole) pattern?", len(v), "quadrupole", o, "detector and pointing directions reshuffled, Earth blocked", pval(o, [s(w) for w in S])
@test
def G03(h):
    b, g = get(gbm, h), R("G03"); n = len(b["mjd"]); o = harm(b["mjd"] * 360)
    return "Fermi GBM bursts", "Does the burst rate follow the solar day (UTC)?", n, "first-harmonic amplitude", o, "uniform times", pval(o, [harm(g.random(n) * 360) for _ in range(5000)])
@test
def G04(h):
    b, g = get(gbm, h), R("G04"); m = b["t90"] > 0; y = np.log(b["t90"][m]); o, p = dipole_perm(vec(b["ra"], b["dec"])[m], y, g, 4000)
    return "Fermi GBM bursts", "Do burst durations change across the sky (dipole)?", int(m.sum()), "dipole in log duration", o, "shuffled between bursts", p
@test
def G05(h):
    b, g = get(gbm, h), R("G05"); m = (b["flnc_band_epeak"] > 5) & (b["flnc_band_epeak"] < 2e4) & (b["t90"] > 2); y = np.log(b["flnc_band_epeak"][m]); o, p = dipole_perm(vec(b["ra"], b["dec"])[m], y, g, 4000)
    return "Fermi GBM long bursts", "Does peak photon energy change across the sky (dipole)?", int(m.sum()), "dipole in log peak energy", o, "shuffled between bursts", p
@test
def G06(h):
    b, v, A, E = get(gsky, h); S = get(gsims, h); t = b["mjd"]
    def s(w):
        P = cKDTree(w).query_pairs(2 * np.sin(np.radians(2.5)), output_type="ndarray"); return np.sum(abs(t[P[:, 0]] - t[P[:, 1]]) < 30)
    o = s(v); sim = [s(w) for w in S]
    return "Fermi GBM bursts", "Do bursts repeat, within 5 degrees and 30 days?", len(v), "number of close pairs", o, f"detector and pointing directions reshuffled (mean {np.mean(sim):.1f})", pval(o, sim)
def batse(h):
    t = heasarc("batsegrb"); hm = lambda s, k: (lambda p: np.nan if len(p) < 2 else (abs(f(p[0])) + f(p[1]) / 60) * k * (-1 if s.strip()[0] == "-" else 1))(s.split())
    t["ra"] = np.array([hm(x, 15) for x in t["ra"]]); t["dec"] = np.array([hm(x, 1) for x in t["dec"]]); t["t90"] = num(t["t90"]); o = pick({k: t[k] for k in ("ra", "dec", "t90", "trigger_num")}, t["trigger_num"], h)
    m = np.isfinite(o["ra"] + o["dec"]); return {k: v[m] for k, v in o.items()}
@test
def G07(h):
    b, v, A, E = get(gsky, h); S = get(gsims, h); B = get(batse, h); w0 = vec(B["ra"], B["dec"]); g = R("G07"); k = 30.
    Y = fib(300); den = lambda w: np.exp(k * (Y @ w.T - 1)).mean(1); G0 = [den(w) for w in S]; m0 = np.mean(G0, 0); sb = [den(vec(g.random(len(w0)) * 360, B["dec"])) for _ in range(1000)]; mb = np.mean(sb, 0)
    c = lambda x, y: np.corrcoef(x / m0 - 1, y / mb - 1)[0, 1]; o = c(den(v), den(w0))
    return "GBM and BATSE bursts", "Do two instruments, 20 years apart, see the same rich and poor patches of sky?", len(v) + len(w0), "map correlation, about 15-degree smoothing", o, "GBM reshuffled as above; BATSE right ascensions randomised", pval(o, [c(x, y) for x, y in zip(G0, sb)])
def fib(n):
    i = np.arange(n) + .5; z = 1 - 2 * i / n; p = np.pi * (1 + 5**.5) * i; r = np.sqrt(1 - z * z); return np.stack([r * np.cos(p), r * np.sin(p), z], 1)
@test
def G08(h):
    t, g = get(gbm_trig, "TGF", h), R("G08"); w = weekday(t["mjd"]); wk = np.floor((t["mjd"] + 2) / 7).astype(int); n = len(w); s = lambda w: np.sum((np.bincount(w, minlength=7) - n / 7)**2 / (n / 7)); o = s(w)
    U, inv = np.unique(np.floor(t["mjd"]), return_inverse=True); cnt = np.bincount(inv); sim = []
    for _ in range(5000): sim.append(np.sum((np.bincount(g.integers(0, 7, len(cnt)), cnt, 7) - n / 7)**2 / (n / 7)))
    return "Fermi GBM terrestrial flashes", "Do gamma-ray flashes from thunderstorms follow the working week?", n, "chi-squared, 7 days", o, "each day's flashes moved to a random weekday together", pval(o, sim)

# ---------- IceCube ----------
@test
def N01(h):
    a, g = get(icecube, h), R("N01"); m = (a["dec"] > 5) & (a["energy"] > 3000); n = m.sum(); o = harm(a["ra"][m])
    return "IceCube northern tracks", "Are higher-energy northern neutrino tracks lopsided in right ascension?", int(n), "first-harmonic amplitude", o, "uniform right ascension (detector at the Pole)", pval(o, [harm(g.random(n) * 360) for _ in range(1000)])
@test
def N02(h):
    a, g = get(icecube, h), R("N02"); m = a["dec"] > 5; o = harm(a["mjd"][m] * 360); d = a["mjd"][m]; n = m.sum()
    return "IceCube northern tracks", "Does the northern neutrino rate follow the solar day?", int(n), "first-harmonic amplitude", o, "uniform time of day", pval(o, [harm(g.random(n) * 360) for _ in range(1000)])
@test
def N03(h):
    a, g = get(icecube, h), R("N03"); m = a["dec"] > 5; t, r, d = a["mjd"][m], a["ra"][m], a["dec"][m]; rot = gmst(t)
    def s(r):
        v = vec(r, d); c = 0
        for k in range(1, 6):
            q = (t[k:] - t[:-k]) * 86400 < 1000
            c += np.sum((v[k:][q] * v[:-k][q]).sum(-1) > np.cos(np.radians(2)))
        return c
    o = s(r); sim = [s(g.random(len(r)) * 360) for _ in range(500)]
    return "IceCube northern tracks", "Do neutrino tracks come in pairs, within 1000 s and 2 degrees?", int(m.sum()), "number of close pairs", o, f"right ascensions randomised (mean {np.mean(sim):.1f})", pval(o, sim)
@test
def N04(h):
    a, g = get(icecube, h), R("N04"); m = (a["dec"] > -5) & (a["dec"] < 70) & (a["energy"] > 1000); v = vec(a["ra"][m], a["dec"][m]); p = get(fgl, "all"); k = (p["CLASS1"] == "") & (abs(p["GLAT"]) > 10) & (p["DEJ2000"] > -4) & (p["DEJ2000"] < 69)
    tr = cKDTree(v); L = 2 * np.sin(np.radians(.5)); s = lambda r: tr.query_ball_point(vec(r, p["DEJ2000"][k]), L, return_length=True).sum(); o = s(p["RAJ2000"][k]); sim = [s(p["RAJ2000"][k] + x) for x in g.uniform(5, 355, 500)]
    return "IceCube and Fermi unidentified", "Do neutrinos favour unidentified gamma-ray sources?", int(k.sum()), "tracks within 1 degree", o, f"source list rotated in right ascension (mean {np.mean(sim):.0f})", pval(o, sim)
@test
def N05(h):
    """Added after N02 fired: southern events (cosmic-ray muons) act as a live-time monitor."""
    a, g = get(icecube, h), R("N05"); m = abs(a["dec"]) > 5; t = a["mjd"][m]; z = np.exp(2j * np.pi * t); north = a["dec"][m] > 5; yr = ((t - t[0]) // 120).astype(int);
    def s(lab): return 2 * abs(z[lab].mean() - z[~lab].mean())
    o = s(north); sim = [s(north[shuffle(g, len(t), yr)]) for _ in range(500)]
    return "IceCube north against south", "Is N02 still there once southern muons are used to track live time?", int(m.sum()), "difference in solar-day harmonic", o, "north/south labels shuffled within 120-day blocks", pval(o, sim)
@test
def X01(h):
    """Daily counts, slow trends removed, compared with counts shifted by 10 to 200 days."""
    a = get(icecube, h); g = get(gbm, h); q = sd(h); e = np.arange(54700, 58300); m = a["dec"] > 5; D = []
    for t in (a["mjd"][m], g["mjd"], q["mjd"]):
        c = np.histogram(t, np.append(e, e[-1] + 1))[0].astype(float); k = np.convolve(c, np.ones(31) / 31, "same"); live = c > .5 * k if c.mean() > 20 else np.ones(len(c), bool); y = (c - k) / np.sqrt(k + .1); y[~live] = 0; D.append(y)
    def s(i, j): return sum(np.mean(x * np.roll(y, z)) for x, y, z in ((D[0], D[1], i), (D[0], D[2], j), (D[1], D[2], j - i)))
    g = R("X01"); o = s(0, 0); sim = [s(*(g.integers(10, 200, 2) * g.choice([-1, 1], 2))) for _ in range(2000)]
    return "IceCube, GBM, Auger", "Do three unrelated detectors have busy days on the same days?", len(e), "sum of daily-count correlations", o, "days shifted by 10 to 200", pval(o, sim)

if __name__ == "__main__":
    half, ids = sys.argv[1], sys.argv[2:] or list(T); rows = []
    for k in ids:
        t0 = clock.time(); d, q, n, st, v, null, p = T[k](half)
        rows.append([k, d, q, int(n), st, f"{v:.4g}", null, f"{p:.4g}"]); print(k, half, f"p={p:.4g}  value={v:.4g}  n={int(n)}  [{clock.time()-t0:.0f}s]", null, flush=True)
    if half == "open" and not sys.argv[2:]:
        out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "TESTS.csv")
        if os.path.exists(out): os.remove(out)
        log(rows, out)
