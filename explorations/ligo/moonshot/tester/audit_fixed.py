"""Stage 1: ordinary mergers with features the corrected search doesn't model. Off-source noise only."""
import sys, numpy as np
import return_search_fixed as F
g, rng = F.g, F.rng; g.rng = rng; X = F.Fixed(); FS = 4096; fr = np.fft.rfftfreq(4*FS, 1/FS)
def calerr(p, amp, deg):
    """smooth random calibration error: cubic through 6 log-spaced points, 20-1000 Hz"""
    from scipy.interpolate import CubicSpline
    out = {}
    for d in p:
        k = np.log(np.geomspace(20, 1000, 6)); x = np.log(np.clip(fr, 20, 1000)); a = CubicSpline(k, rng.normal(0, amp, 6))(x); b = CubicSpline(k, rng.normal(0, np.radians(deg), 6))(x)
        out[d] = np.fft.irfft(np.fft.rfft(p[d])*(1 + a)*np.exp(1j*b))
    return out
def show(tag, make, n=200, cal=None):
    s0, s, s1 = [], [], []
    for _ in range(n):
        p = g.parts(make()); p = calerr(p, *cal) if cal else p; s0.append(X.run(g.add(p, g.zero))["stat"]); D = g.add(p, g.segs()); s.append(X.run(D)["stat"]); s1.append(g.S.run(D)["stat"])
    print(f"{tag}: corrected search, no noise median {np.median(s0):.2f} max {max(s0):.2f}; with noise p50 {np.median(s):.2f} p95 {np.percentile(s, 95):.2f} max {max(s):.2f} | registered search p50 {np.median(s1):.2f} p95 {np.percentile(s1, 95):.2f} max {max(s1):.2f}", flush=True)
nm = lambda: list(g.cache)[rng.integers(5)]
show("NR, no calibration error", lambda: g.nr(nm(), g.M(), g.iso(), g.U()))
show("NR, 3% and 2 degree calibration error", lambda: g.nr(nm(), g.M(), g.iso(), g.U()), cal=(.03, 2))
show("NR, 7% and 4 degree calibration error", lambda: g.nr(nm(), g.M(), g.iso(), g.U()), cal=(.07, 4))
for ap in ("IMRPhenomXPHM", "IMRPhenomTPHM"): show(ap + ", mass ratio 1-1.25, spins to 0.25", lambda: g.model(ap, g.M(), rng.uniform(1, 1.25), g.sph(.25), g.sph(.25), g.iso(), g.U()))
