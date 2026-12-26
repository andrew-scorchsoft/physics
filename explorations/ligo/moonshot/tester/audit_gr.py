"""Stage 1: what does ordinary general relativity alone leave in the statistic? Injects numerical-relativity
mergers (SXS, all modes to l=6) and higher-mode models into real off-source noise. No merger data.
Usage: audit_gr.py <folder with SXS_*.npz made by get_sxs.py>"""
import sys, os, glob, json
import numpy as np
sys.argv = sys.argv if len(sys.argv) > 1 else sys.argv + ["."]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import return_search as rs
from scipy.signal.windows import tukey
import lal, lalsimulation as ls
FS = 4096; noise = {d: [rs.fetch(d, *o) for o in rs.OFF] for d in ("H1", "L1")}; S = rs.Search(noise); rng = np.random.default_rng(77)
MT = 4.925490947e-6
cache = {os.path.basename(p)[4:-4]: np.load(p) for p in sorted(glob.glob(sys.argv[1] + "/SXS_*.npz"))}
def finish(h, t):
    """complex strain on time grid t (s, peak at 0) -> 4 s array at FS, peak at 2 s, tapered start"""
    g = (np.arange(4*FS) - 2*FS)/FS; r = np.interp(g, t, h.real, 0, 0) + 1j*np.interp(g, t, h.imag, 0, 0)
    i = np.argmax(g >= max(t[0], -1.5)); n = int(.15*FS); r[:i] = 0; r[i:i + n] *= np.sin(np.linspace(0, np.pi/2, n))**2
    e = np.argmax(g > t[-1]) if t[-1] < g[-1] else 0
    if e: r[e:] = r[e - 1]                                       # hold the memory offset, high-passed later
    return r
def nr(name, M, inc, phi):
    c = cache[name]; h = 0
    for (l, m), v in zip(c["lm"], c["h"].T): h = h + v*lal.SpinWeightedSphericalHarmonic(inc, phi, -2, int(l), int(m))
    return finish(h, c["t"]*M*MT)
def model(ap, M, q, c1, c2, inc, phi):
    a = getattr(ls, ap); hp, hc = ls.SimInspiralChooseTDWaveform(M*q/(1+q)*lal.MSUN_SI, M/(1+q)*lal.MSUN_SI, *c1, *c2, 4e8*lal.PC_SI, inc, phi, 0, 0, 0, 1/16384, 20., 20., None, a)
    h = hp.data.data - 1j*hc.data.data; t = np.arange(len(h))/16384; return finish(h, t - t[np.argmax(abs(h))])
def segs():
    o = {}
    for d in noise:
        x = noise[d][rng.integers(2)]; i = rng.integers(0, len(x) - 4*FS); o[d] = x[i:i + 4*FS]
    return o
hp = lambda x: rs.filt(x)
def parts(z, snr=80.):
    e = {d: (z*np.exp(2j*np.pi*rng.random())).real for d in noise}
    n = np.sqrt(sum(S.snr2(d, hp(v), hp(v)) for d, v in e.items())); return {d: v*snr/n for d, v in e.items()}
def add(g, seg, ret=None): return {d: seg[d] + g[d] + (ret[d] if ret else 0) for d in g}
def echo(snr, tau=None, sl=None):
    z0 = {d: np.zeros(4*FS) for d in noise}; e = {}; sh = rs.shapes()[rng.integers(4) if sl is None else sl]; tau = rng.uniform(9.5e-3, 13e-3) if tau is None else tau
    for d in noise:
        v = np.zeros(4*FS); v[2*FS - FS//4 + int(round(tau*FS)):][:FS] = np.roll((sh*np.exp(2j*np.pi*rng.random())).real, FS//4); e[d] = v
    n = np.sqrt(sum(S.snr2(d, v, v) for d, v in e.items())); return {d: v*snr/n for d, v in e.items()}
zero = {d: np.zeros(4*FS) for d in noise}
def report(tag, make, n=300, ret=0):
    c, s, u, w = [], [], [], []
    cal = np.genfromtxt(os.path.join(rs.RES, "calibration.csv"), delimiter=",", names=True)
    for _ in range(n):
        g = parts(make()); r = echo(ret) if ret else None
        c.append(S.run(add(g, zero, r))["stat"]); R = S.run(add(g, segs(), r)); s.append(R["stat"]); w.append(R["delay_ms"]); u.append(np.interp(R["stat"], cal["p5"], cal["return_snr"]))
    row = dict(case=tag, n=n, return_snr=ret, no_noise_median=np.median(c), no_noise_max=max(c), p5=np.percentile(s, 5), median=np.median(s), p95=np.percentile(s, 95), p99=np.percentile(s, 99), max=max(s),
               share_above_5p19=np.mean(np.array(s) > 5.19), UL_median=np.median(u), UL_max=max(u), share_excluded=np.mean(np.array(u) < 45))
    row = {k: (v if isinstance(v, (str, int)) else round(float(v), 3)) for k, v in row.items()}; print(row, flush=True); rows.append(row)
rows = []
iso = lambda: np.arccos(rng.uniform(-1, 1)); M = lambda: rng.uniform(69.5, 73.5); U = lambda: 2*np.pi*rng.random()
def sph(a):
    v = rng.normal(size=3); return tuple(v/np.linalg.norm(v)*a*rng.random())
if __name__ == "__main__":
    g = S.gr; z = np.zeros(4*FS, complex); z[2*FS - S.ip:][:len(g)] = g
    report("script's own (2,2) template", lambda: z)
    for k in cache:
        report("NR " + k + ", inclination 0-45 or 135-180 deg", lambda: nr(k, M(), rng.choice([0, 1])*np.pi + rng.choice([1])*0 + np.arccos(rng.uniform(np.cos(np.pi/4), 1)), U()))
        report("NR " + k + ", any inclination", lambda: nr(k, M(), iso(), U()))
    report("NR SXS_BBH_0180, edge-on", lambda: nr([k for k in cache if "0180" in k][0], M(), np.pi/2, U()))
    for ap in ("IMRPhenomXPHM", "IMRPhenomTPHM", "SEOBNRv4HM"):
        mk = (lambda ap=ap: model(ap, M(), rng.uniform(1, 1.25), sph(.25), sph(.25), iso(), U())) if ap != "SEOBNRv4HM" else (lambda: model("SEOBNRv4HM", M(), rng.uniform(1, 1.25), (0, 0, rng.uniform(-.2, .2)), (0, 0, rng.uniform(-.2, .2)), iso(), U()))
        try: report(ap + ", spins to 0.25, any inclination", mk, 150)
        except Exception as e: print(ap, "failed", repr(e)[:200])
    for snr in (5, 10, 20, 45): report("NR SXS_BBH_0180 + return", lambda: nr([k for k in cache if "0180" in k][0], M(), iso(), U()), 300, snr)
    import csv
    with open(os.path.join(HERE, "gr_only.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
