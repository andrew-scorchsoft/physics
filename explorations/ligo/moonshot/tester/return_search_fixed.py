"""Corrected copy of the search, written by the tester before unblinding. See STAGE1.md.

The change: the registered search fits two free ringdown modes from 6 ms after the peak. Nothing ties their
size to the merger, so they can swallow a return that rises gently and then rings. Here the ordinary signal is
a numerical-relativity merger (SXS) fitted from 150 ms BEFORE the peak, so its size after the peak is pinned.
The parameters are chosen on data up to 5 ms after the peak. Small errors in time and mass, and a free (4,4)
part, are fitted together with the return. The set of return shapes is also wider.

  return_search_fixed.py <sxs folder> --calibrate     noise and fakes only
  return_search_fixed.py <sxs folder> --on-source     the merger"""
import sys, os, json, csv
import numpy as np
from scipy.linalg import solve_triangular, toeplitz, cholesky
HERE = os.path.dirname(os.path.abspath(__file__))
import audit_gr as g
from audit_gr import S, rs, FS, noise
rng = np.random.default_rng(int(os.environ.get("SEED", 4242)))
A0, A1, A2 = int(.150*FS), int(.005*FS), int(.0957*FS)        # window: -150 ms, +5 ms (choice of parameters), +95.7 ms
N = A0 + A2; NE = A0 + A1; OFFS = range(-6, 7); MASS = np.arange(67.5, 76.01, .5); D8 = np.arange(8.5e-3, 14.01e-3, .25e-3)
f = np.arange(FS)*1.0

def early_late(z): return z[2*FS - A0:2*FS + A2]
def nrmode(name, M, l, m):
    c = g.cache[name]; k = [i for i, (a, b) in enumerate(c["lm"]) if (a, b) == (l, m)][0]; return g.finish(c["h"][:, k], c["t"]*M*g.MT)
def bank():
    """10 return shapes, analytic, peak at index 0 of a circular 1 s array"""
    out = {f"burst{p}": z for p, z in zip(rs.SLOPES, rs.shapes())}; nm = [k for k in g.cache if "0180" in k][0]
    H = np.fft.fft(np.conj(nrmode(nm, 71.4, 2, 2)))[::4]; H2 = np.fft.fft(nrmode(nm, 71.4, 2, 2))[::4]; pos = (f > 0) & (f < 2000)
    H = np.where(pos, H if (abs(H[pos])**2).sum() > (abs(H2[pos])**2).sum() else H2, 0)
    def nrm(E): z = np.fft.ifft(E); z = np.roll(z, -np.argmax(abs(z))); return z/abs(z).max()
    for c, w in ((220, 20), (250, 15), (250, 30), (280, 20)): out[f"wave{c}_{w}"] = nrm(H*(1 + np.exp(-(f - c)/w))**-.5)
    t = (np.arange(FS) - FS//2)/FS
    for sg in (1, 3): out[f"rise{sg}"] = np.roll(np.exp(2j*np.pi*250*t)*np.where(t < 0, np.exp(-t**2/2/(sg*1e-3)**2), np.exp(-t/4.1e-3)), -FS//2)
    return out
BANK = bank()

class Fixed:
    def __init__(self):
        self.U, self.UE = {}, {}
        for d in noise:
            w = np.hanning(4*FS); y = [rs.filt(x)[2*FS:] for x in noise[d]]
            P = np.median([abs(np.fft.rfft(w*v[i:i + 4*FS]))**2 for v in y for i in range(0, len(v) - 4*FS, 2*FS)], 0)/np.log(2)/np.sum(w**2)
            C = toeplitz(np.fft.irfft(np.maximum(P, 1e-2*np.median(P[400:1200])))[:N]); self.U[d] = cholesky(C); self.UE[d] = self.U[d][:NE, :NE]
        F = lambda z: np.array([rs.filt(z.real), rs.filt(z.imag)]).T
        self.cand = []
        for nm in g.cache:
            Z = {M: F(nrmode(nm, M, 2, 2)) for M in np.r_[MASS, MASS[-1] + .5, MASS[0] - .5]}
            for M in MASS: self.cand.append((nm, M, Z[M], (Z[M + .5] - Z[M - .5]), F(nrmode(nm, M, 4, 4))))
        self.E = {d: {} for d in noise}
        for d in noise:
            for i, c in enumerate(self.cand):
                for o in OFFS:
                    q, _ = np.linalg.qr(solve_triangular(self.UE[d], c[2][2*FS - A0 - o:][:NE], trans="T")); self.E[d][i, o] = q.astype(np.float32)
            self.E[d] = (list(self.E[d]), np.array(list(self.E[d].values())))
        self.full = {}
        self.ret = {}
        for k, z in BANK.items():
            for tau in D8:
                v = np.roll(z, FS//4 + int(round(tau*FS))); q = np.zeros((4*FS, 2)); q[2*FS - FS//4:][:FS] = np.array([v.real, v.imag]).T
                self.ret[k, round(tau*1e3, 2)] = np.array([rs.filt(c) for c in q.T]).T[2*FS - A0:][:N]
        self.wret = {d: {k: solve_triangular(self.U[d], v, trans="T") for k, v in self.ret.items()} for d in noise}
        self.stack = {d: np.array(list(self.wret[d].values())) for d in noise}; self.keys = list(self.ret)
    def base(self, d, i, o):
        if (d, i, o) not in self.full:
            _, _, z, dm, z4 = self.cand[i]; cut = lambda a: a[2*FS - A0 - o:][:N]; dt = np.gradient(z, axis=0)
            q, _ = np.linalg.qr(solve_triangular(self.U[d], np.c_[cut(z), cut(dt), cut(dm), cut(z4)], trans="T")); a = self.stack[d]
            r = a - np.einsum("ij,kjl->kil", q, np.einsum("ij,kil->kjl", q, a)); R = np.linalg.inv(np.einsum("kil,kim->klm", r, r)); self.full[d, i, o] = (q, r, R)
        return self.full[d, i, o]
    def run(self, data):
        got, y = {}, {}
        for d, x in data.items():
            ip = S.peak(d, x); y[d] = rs.filt(x)[ip - A0:][:N]; we = solve_triangular(self.UE[d], y[d][:NE], trans="T")
            keys, Q = self.E[d]; p = (np.einsum("kij,i->kj", Q, we.astype(np.float32))**2).sum(1).reshape(len(self.cand), len(OFFS)); got[d] = (p.max(1), p.argmax(1))
        i = int(np.argmax(sum(got[d][0] for d in data))); tot, chi, per = 0, {}, {}
        for d in data:
            q, r, R = self.base(d, i, list(OFFS)[got[d][1][i]]); w = solve_triangular(self.U[d], y[d], trans="T"); w = w - q @ (q.T @ w)
            b = np.einsum("kij,i->kj", r, w); per[d] = np.einsum("kj,kjl,kl->k", b, R, b); tot = tot + per[d]; chi[d] = float(w @ w)
        k = int(np.argmax(tot)); return dict(stat=float(tot[k]**.5), shape=self.keys[k][0], delay_ms=float(self.keys[k][1]), per_det={d: float(per[d][k]**.5) for d in data}, chi2=chi, dof=N - 8, waveform=self.cand[i][0], mass=float(self.cand[i][1]))

def place(z, snr, tau):
    e = {}
    for d in noise:
        v = np.zeros(4*FS); v[2*FS - FS//4 + int(round(tau*FS)):][:FS] = np.roll((z*np.exp(2j*np.pi*rng.random())).real, FS//4); e[d] = v
    n = np.sqrt(sum(S.snr2(d, v, v) for d, v in e.items())); return {d: v*snr/n for d, v in e.items()}

if __name__ == "__main__":
    X = Fixed(); names = list(g.cache); cal = os.path.join(HERE, "calibration_fixed.csv")
    if "--calibrate" in sys.argv:
        g.rng = rng; pool = [g.nr(names[rng.integers(len(names))], rng.uniform(69.5, 73.5), g.iso(), g.U()) for _ in range(300)]
        def trial(ret=None): return X.run(g.add(g.parts(pool[rng.integers(300)], rng.uniform(72, 84)), g.segs(), ret))["stat"]
        rows = []
        def row(case, tau, snr, n):
            s = np.array([trial(None if snr == 0 else place(BANK[case], snr, tau*1e-3)) for _ in range(n)]); r = [case, tau, snr, n, *np.round(np.percentile(s, [1, 5, 50, 95, 99]), 2), round(s.max(), 2)]; rows.append(r); print(r, flush=True)
        row("none", 0, 0, 2000)
        for k in BANK:
            for tau in (8.5, 9.9, 11.5, 14.0):
                for snr in (10, 20, 45): row(k, tau, snr, 100)
        with open(cal, "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow("return_shape delay_ms return_snr trials p1 p5 p50 p95 p99 max".split()); w.writerows(rows)
    elif "--on-source" in sys.argv:
        data = {d: rs.fetch(d, 315.2, 319.2, allow=True) for d in noise}; r = X.run(data); C = list(csv.DictReader(open(cal))); lim = {}
        for k in BANK:
            for tau in ("8.5", "9.9", "11.5", "14.0"):
                c = [(0., float(C[0]["p5"]))] + [(float(q["return_snr"]), float(q["p5"])) for q in C if q["return_shape"] == k and q["delay_ms"] == tau]
                lim[f"{k}@{tau}ms"] = round(float(np.interp(r["stat"], [q[1] for q in c], [q[0] for q in c])), 1)
        r.update(noise_p99=float(C[0]["p99"]), noise_max=float(C[0]["max"]), upper_limit_95_by_shape=lim, upper_limit_95_worst=max(lim.values())); print(json.dumps(r, indent=1)); json.dump(r, open(os.path.join(HERE, "on_source_fixed.json"), "w"), indent=1)
