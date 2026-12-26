"""After L2 passed at p = 0.018: ordinary explanations for shower energy depending on array position.
Uses both halves, so everything here is exploratory."""
from tests import *
U = np.array([np.cos(np.radians(-24)), np.sin(np.radians(-24))])
def go(a, words, extra=(), y=None, n=5000):
    g = R(words); y = np.log(a["sd_energy"]) if y is None else y; y = detrend(y, a["mjd"], *extra); ph = np.arctan2(a["sd_northing"] - a["sd_northing"].mean(), a["sd_easting"] - a["sd_easting"].mean())
    E = 2 * np.stack([np.cos(ph), np.sin(ph)], 1); x = (E - E.mean(0)) @ U; y = y - y.mean(); o = np.mean(x * y); s = np.array([np.mean(x * g.permutation(y)) for _ in range(n)])
    print(f"{words:58s} n={len(y):6d}  value={o:+.4f}  sigma={o/s.std():+.2f}  one-sided p={pval(o, s):.4f}"); return o
cut = lambda a, m: {k: v[m] for k, v in a.items()}
a = sd("all"); go(a, "all showers above 2.5 EeV")
for e in (3, 4, 5, 8): go(cut(a, a["sd_energy"] >= e), f"above {e} EeV")
for lo, hi in ((2.5, 3), (3, 5)): go(cut(a, (a["sd_energy"] >= lo) & (a["sd_energy"] < hi)), f"{lo} to {hi} EeV")
go(cut(a, a["sd_theta"] < 38), "steep showers, under 38 degrees"); go(cut(a, a["sd_theta"] >= 38), "slanted showers, 38 to 60 degrees")
t = np.median(a["mjd"]); go(cut(a, a["mjd"] < t), "first half of the years"); go(cut(a, a["mjd"] >= t), "second half of the years")
go(a, "after removing altitude trend", (a["sd_altitude"],)); go(a, "after removing zenith and season", (a["sd_theta"], a["mjd"] % 365.25))
print("altitude quartile edges", np.quantile(a["sd_altitude"], [0, .25, .5, .75, 1]).round(0)); ly = detrend(np.log(a["sd_energy"]), a["mjd"])
q = qbin(a["sd_altitude"], 4); print("mean log-energy residual by altitude quartile", [f"{ly[q==i].mean():+.4f}+-{ly[q==i].std()/np.sqrt((q==i).sum()):.4f}" for i in range(4)])
ph = np.degrees(np.arctan2(a["sd_northing"] - a["sd_northing"].mean(), a["sd_easting"] - a["sd_easting"].mean())) % 360
print("by sector from east, anticlockwise", [f"{i*45}:{ly[(ph//45)==i].mean():+.4f}+-{ly[(ph//45)==i].std()/np.sqrt(((ph//45)==i).sum()):.4f}" for i in range(8)])
m = np.isfinite(a["fd_totalEnergy"]) & (a["fd_hdCalibEye"] == 1); h = cut(a, m); go(h, "surface/fluorescence energy ratio, hybrids", (h["sd_theta"],), np.log(h["sd_energy"] / h["fd_totalEnergy"]))
g = R("best"); y = ly - ly.mean(); e = np.exp(1j * np.radians(ph)); e -= e.mean(); o = 2 * abs(np.mean(e * y)); print("both halves, any direction: amplitude", round(o, 4), "two-sided p", pval(o, [2 * abs(np.mean(e * g.permutation(y))) for _ in range(20000)]))
x = np.cos(np.radians(ph + 24)); print("rank correlation between altitude and the claimed direction", np.corrcoef(ranks(a["sd_altitude"]), ranks(x))[0, 1].round(3))
A = np.stack([np.ones(len(x)), a["sd_easting"] - a["sd_easting"].mean(), a["sd_northing"] - a["sd_northing"].mean()], 1); c = np.linalg.lstsq(A, a["sd_altitude"], rcond=None)[0]
print("downhill direction of the array, degrees from east:", np.degrees(np.arctan2(-c[2], -c[1])).round(1), " slope, degrees:", np.degrees(np.hypot(c[1], c[2])).round(2))
# plant and scramble, open half, same statistic as L2
o = sd("open"); ph = np.arctan2(o["sd_northing"] - o["sd_northing"].mean(), o["sd_easting"] - o["sd_easting"].mean()); E = 2 * np.stack([np.cos(ph), np.sin(ph)], 1); x = (E - E.mean(0)) @ U; ly = np.log(o["sd_energy"])
def pv(y):
    y = detrend(y, o["mjd"]); y = y - y.mean(); v = np.mean(x * y); return pval(v, [np.mean(x * g.permutation(y)) for _ in range(1000)])
for s in (0, .02, .04):
    p = np.array([pv(g.permutation(ly) + s * np.cos(ph + np.radians(24))) for _ in range(40)]); print(f"planted {s:.0%} change on scrambled energies: caught at p<0.05 in {(p < .05).sum()} of 40")
