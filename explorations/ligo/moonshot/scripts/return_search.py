"""Search GW250114 for the single return predicted by alpha = 8 pi. See PREDICTION.md.

  python3 return_search.py --calibrate   noise and fake signals only, never the merger
  python3 return_search.py --on-source   the real thing: ONE run, by an agent that didn't write this

Data come from gwosc.org in small pieces and are kept in $LIGO_CACHE, never in the repo.
--calibrate never downloads anything within 8 s of the merger."""
import argparse, csv, io, json, os, sys
import numpy as np
from scipy.linalg import cho_factor, solve_triangular, toeplitz
from scipy.signal import butter, sosfilt

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
CACHE = os.environ.get("LIGO_CACHE", "/tmp/ligo_moonshot_cache")
FS, GPS, START = 4096, 1420878141.2, 1420877824
URL = "https://gwosc.org/archive/data/O4b_4KHZ_R1/1420820480/{0}-{1}_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5"
MS = 67.93*4.925490947e-6
# Kerr mode frequencies M*omega at spin 0.6725, from the public `qnm` package
MODES = [(0.52087, 0.08176), (0.50862, 0.24733)]          # (2,2,0) and (2,2,1); chosen on fake signals only
T0, DUR = 6e-3, 0.09                      # fitted window, seconds after the peak
DELAYS = np.arange(8.5e-3, 14.01e-3, 0.25e-3); SLOPES = (0, 1, 2, 3)
OFF = [(20, 300), (330, 600)]             # seconds into the file; the merger is at 317.2
SOS = butter(8, 25/(FS/2), "high", output="sos")


def fetch(det, a, b, allow=False):
    if not allow and a < 317.2 + 8 and b > 317.2 - 8: raise SystemExit("refused: too close to the merger")
    os.makedirs(CACHE, exist_ok=True); p = os.path.join(CACHE, f"{det}_{a}_{b}.npy")
    if os.path.exists(p): return np.load(p, allow_pickle=False)
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "data-anomalies", "gravitational-waves", "scripts"))
    import h5py, urllib.request
    from remote_hdf5 import RangeFile
    url = URL.format(det[0], det)
    size = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).headers["Content-Length"])
    with h5py.File(io.BufferedReader(RangeFile(url, size, 1 << 20), 1 << 20), "r") as f:
        assert int(f["meta/GPSstart"][()]) == START
        x = f["strain/Strain"][int(a*FS):int(b*FS)].astype(float)*1e21
    assert np.isfinite(x).all(); np.save(p, x); return x


def shapes():
    """Stand-in returns: a burst through a barrier that opens above 184 Hz, then 250 Hz ringing.
    Peak at index 0 of a circular array of n samples. Returned as (slope, 2 quadratures, n)."""
    n = FS; f = np.arange(n)*FS/n; out = []
    for p in SLOPES:
        E = np.where((f > 184) & (f < 1500), (1 + np.exp(-(np.maximum(f, 1) - 250)/20))**-0.5*np.maximum(f, 1)**(-float(p)), 0)
        z = np.fft.ifft(E*np.exp(1j*np.arctan2(f - 250, 1/(2*np.pi*4.1e-3)))); z = np.roll(z, -np.argmax(abs(z)))
        out.append(z/abs(z).max())
    return out


def filt(x): return sosfilt(SOS, x)


class Search:
    def __init__(self, noise):
        self.n = int(DUR*FS); self.i0 = int(round(T0*FS)); self.C = {}; self.noise = noise
        for d, blocks in noise.items():
            w = np.hanning(4*FS); y = [filt(x)[2*FS:] for x in blocks]
            P = np.median([abs(np.fft.rfft(w*v[i:i + 4*FS]))**2 for v in y for i in range(0, len(v) - 4*FS, 2*FS)], 0)/np.log(2)/np.sum(w**2)
            P = np.maximum(P, 1e-2*np.median(P[400:1200]))         # floor keeps the matrix well behaved
            self.C[d] = cho_factor(toeplitz(np.fft.irfft(P)[:self.n]))
        t = (self.i0 + np.arange(self.n))/FS
        self.base = np.array([g*np.exp(-wi*t/MS) for wr, wi in MODES for g in (np.cos(wr*t/MS), np.sin(wr*t/MS))]).T
        self.tmpl = {}
        for s, z in zip(SLOPES, shapes()):
            for tau in DELAYS:
                full = np.roll(np.r_[z[:FS//2], z[FS//2:]], FS//4 + int(round(tau*FS)))   # zero time at FS//4
                q = [filt(full.real), filt(full.imag)]
                self.tmpl[s, round(tau*1e3, 2)] = np.array([v[FS//4 + self.i0:][:self.n] for v in q]).T
        # pre-compute whitened projections
        self.proj = {}
        for d in noise:
            U = np.triu(self.C[d][0]); W = lambda A, U=U: solve_triangular(U, A, trans="T")
            B, _ = np.linalg.qr(W(self.base)); self.proj[d] = (W, B, {})
            for k, A in self.tmpl.items():
                a = W(A); a = a - B @ (B.T @ a); q, _ = np.linalg.qr(a); self.proj[d][2][k] = q
        g = np.loadtxt(os.path.join(RES, "gr_template.csv"), delimiter=",", skiprows=1)
        self.gr = g[:, 1] + 1j*g[:, 2]; self.ip = int(np.argmin(abs(g[:, 0]))); self.gr[:512] *= np.linspace(0, 1, 512)
        self.asd = {}
        for d, blocks in noise.items():
            seg = [abs(np.fft.rfft(np.hanning(4*FS)*x[i:i + 4*FS]))**2 for x in blocks for i in range(0, len(x) - 4*FS, 4*FS)]
            self.asd[d] = np.median(seg, 0)/np.log(2)/np.sum(np.hanning(4*FS)**2)      # power per sample, two-sided

    def snr2(self, d, a, b):                        # inner product of two 4 s arrays
        A, B = np.fft.rfft(a, 4*FS), np.fft.rfft(b, 4*FS); f = np.arange(len(A))/4; ok = (f > 20) & (f < 1000)
        return 2*np.sum((np.conj(A)*B).real[ok]/self.asd[d][ok])/(4*FS)

    def peak(self, d, x):
        """Sample index of the merger peak in a 4 s stretch, by matched filter near its middle."""
        X = np.fft.fft(x*np.r_[np.linspace(0, 1, 2048), np.ones(4*FS - 4096), np.linspace(1, 0, 2048)]); G = np.fft.fft(self.gr, 4*FS)
        f = np.fft.fftfreq(4*FS, 1/FS); w = np.where((f > 20) & (f < 1000), 1/np.interp(abs(f), np.arange(len(self.asd[d]))/4, self.asd[d]), 0)
        z = abs(np.fft.ifft(X*np.conj(G)*w)); z = np.roll(z, self.ip); k = 2*FS
        return k - FS//4 + int(np.argmax(z[k - FS//4:k + FS//4]))

    def run(self, data):
        r = {}
        for d, x in data.items():
            ip = self.peak(d, x); y = filt(x)[ip + self.i0:][:self.n]; W, B, Q = self.proj[d]; w = W(y); w = w - B @ (B.T @ w)
            r[d] = {k: float(((q.T @ w)**2).sum()) for k, q in Q.items()}; r[d]["chi2"] = float(w @ w)
        keys = list(self.tmpl); tot = {k: sum(r[d][k] for d in data) for k in keys}; best = max(tot, key=tot.get)
        return dict(stat=tot[best]**0.5, slope=best[0], delay_ms=best[1], per_det={d: r[d][best]**0.5 for d in data},
                    chi2={d: r[d]["chi2"] for d in data}, dof=self.n - 2*len(MODES))

    def fake(self, rng, segs, echo_snr, gr_snr=80.0):
        """Noise + ordinary signal + optional return, with random phase, delay and shape."""
        data, parts = {}, {}; sh = shapes()[rng.integers(4)]; tau = rng.uniform(9.5e-3, 13e-3); ph = np.exp(2j*np.pi*rng.random(2))
        for j, d in enumerate(segs):
            s = np.zeros(4*FS); p0 = 2*FS + int(rng.integers(-40, 40)); v = (self.gr*np.exp(2j*np.pi*rng.random())).real
            s[p0 - self.ip:p0 - self.ip + len(v)] = v
            e = np.zeros(4*FS); z = np.roll((sh*ph[j]).real, FS//4); e[p0 - FS//4 + int(round(tau*FS)):][:FS] = z
            parts[d] = (s, e)
        ns = np.sqrt(sum(self.snr2(d, s, s) for d, (s, e) in parts.items())); ne = np.sqrt(sum(self.snr2(d, e, e) for d, (s, e) in parts.items()))
        for d in segs: data[d] = segs[d] + parts[d][0]*gr_snr/ns + parts[d][1]*echo_snr/ne
        return data


def main():
    ap = argparse.ArgumentParser(); g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--calibrate", action="store_true"); g.add_argument("--on-source", action="store_true"); a = ap.parse_args()
    noise = {d: [fetch(d, *o) for o in OFF] for d in ("H1", "L1")}; S = Search(noise); rng = np.random.default_rng(250114)
    cal = os.path.join(RES, "calibration.csv")
    if a.calibrate:
        def segs():
            out = {}
            for d in noise:                                      # independent times: no real signal can line up
                x = noise[d][rng.integers(2)]; i = rng.integers(0, len(x) - 4*FS); out[d] = x[i:i + 4*FS]
            return out
        rows = []
        for snr, n in ((0, 2000), (5, 200), (8, 200), (10, 200), (15, 200), (20, 200), (30, 200), (45, 200)):
            st = np.array([S.run(S.fake(rng, segs(), snr))["stat"] for _ in range(n)])
            rows.append([snr, n, *np.round(np.percentile(st, [1, 5, 50, 95, 99]), 2), round(st.max(), 2)]); print(rows[-1], flush=True)
        with open(cal, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n"); w.writerow("return_snr trials p1 p5 p50 p95 p99 max".split()); w.writerows(rows)
        return
    c = np.genfromtxt(cal, delimiter=",", names=True)
    data = {d: fetch(d, 315.2, 319.2, allow=True) for d in noise}; r = S.run(data)
    r["noise_p99"], r["noise_max"] = float(c["p99"][0]), float(c["max"][0])
    r["upper_limit_95"] = float(np.interp(r["stat"], c["p5"], c["return_snr"]))
    r["verdict"] = ("model excluded" if r["upper_limit_95"] < 45 else "not excluded") + (", nothing above noise" if r["stat"] <= r["noise_max"] else ", EXCESS: do not interpret, get a referee")
    print(json.dumps(r, indent=1))
    with open(os.path.join(RES, "on_source.json"), "w") as f: json.dump(r, f, indent=1)


if __name__ == "__main__": main()
