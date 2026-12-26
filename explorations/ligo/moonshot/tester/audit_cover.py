"""Stage 1: does the 95% limit cover? How much of a return can the two-mode fit soak up? Off-source noise only.
Usage: audit_cover.py <folder with SXS npz>"""
import sys, csv, os, numpy as np
import audit_gr as g
from audit_gr import S, rs, rng, FS
S0 = S; cal = np.genfromtxt(os.path.join(rs.RES, "calibration.csv"), delimiter=",", names=True)
UL = lambda s: np.interp(s, cal["p5"], cal["return_snr"])
nrname = [k for k in g.cache if "0180" in k][0]
pool = [g.nr(nrname, g.M(), g.iso(), g.U()) for _ in range(150)]
gr = lambda: g.parts(pool[rng.integers(150)])
def place(z, snr, tau):
    """z: analytic signal peaking at index 0 of a circular 1 s array"""
    e = {}
    for d in g.noise:
        v = np.zeros(4*FS); v[2*FS - FS//4 + int(round(tau*FS)):][:FS] = np.roll((z*np.exp(2j*np.pi*rng.random())).real, FS//4); e[d] = v
    n = np.sqrt(sum(S.snr2(d, v, v) for d, v in e.items())); return {d: v*snr/n for d, v in e.items()}
rows = []
def test(tag, z, snr, tau, n=400):
    s, kept, unproj = [], [], []
    for _ in range(n):
        r = place(z() if callable(z) else z, snr, tau() if callable(tau) else tau); s.append(S.run(g.add(gr(), g.segs(), r))["stat"])
        a = b = 0
        for d in r:                                              # noiseless: energy in the window, and left after the two modes
            W, B, Q = S.proj[d]; w = W(rs.filt(r[d])[2*FS + S.i0:][:S.n]); a += w @ w; w = w - B @ (B.T @ w); b += w @ w
        unproj.append(np.sqrt(a)); kept.append(np.sqrt(b))
    s = np.array(s); row = dict(case=tag, true_snr=snr, n=n, in_window=np.mean(unproj), after_two_modes_mean=np.mean(kept), after_two_modes_min=min(kept), stat_min=s.min(), stat_p5=np.percentile(s, 5), stat_median=np.median(s), wrongly_excluded=np.mean(UL(s) < snr))
    row = {k: v if isinstance(v, (str, int)) else round(float(v), 3) for k, v in row.items()}; rows.append(row); print(row, flush=True)
sh = rs.shapes(); anyt = lambda: rng.uniform(9.5e-3, 13e-3)
for snr in (10, 20, 30, 44.99): test("as calibrated: any shape, any delay 9.5-13 ms", lambda: sh[rng.integers(4)], snr, anyt, 2000)
for p in range(4):
    for tau in (8.5, 9.9, 11, 13, 14): test(f"shape {p}, delay {tau} ms", sh[p], 44.99, tau*1e-3)
# shapes not in the search bank
f = np.arange(FS)*1.0
def norm(E): z = np.fft.ifft(E); z = np.roll(z, -np.argmax(abs(z))); return z/abs(z).max()
wave = np.conj(g.nr(nrname, 71.4, 0.5, 0.)); H = np.fft.fft(wave)[::4][:FS]*np.where((f > 0) & (f < 2000), 1, 0)
H0 = np.fft.fft(g.nr(nrname, 71.4, 0.5, 0.))[::4]*np.where((f > 0) & (f < 2000), 1, 0); H = H if (abs(H)**2).sum() > (abs(H0)**2).sum() else H0
for c, w in ((250, 15), (250, 30), (220, 20), (280, 20)):
    zz = norm(H*(1 + np.exp(-(f - c)/w))**-.5); test(f"merger wave through a barrier at {c} Hz, width {w}", zz, 44.99, anyt); test(f"merger wave through a barrier at {c} Hz, width {w}, 9.9 ms", zz, 44.99, 9.9e-3)
t = np.arange(FS)/FS; test("bare 250 Hz ringdown with a sharp start, 9.9 ms", np.exp(2j*np.pi*250*t - t/4.1e-3), 44.99, 9.9e-3)
test("bare 250 Hz ringdown with a sharp start, 8.5 ms", np.exp(2j*np.pi*250*t - t/4.1e-3), 44.99, 8.5e-3)
tt = (np.arange(FS) - FS//2)/FS
for sg in (1, 2, 3): test(f"gradual start ({sg} ms rise) then 250 Hz ringdown, 9.9 ms", np.roll(np.exp(2j*np.pi*250*tt)*np.where(tt < 0, np.exp(-tt**2/2/(sg*1e-3)**2), np.exp(-tt/4.1e-3)), -FS//2), 44.99, 9.9e-3)
with open(os.path.join(g.HERE, "coverage.csv"), "w", newline="") as h:
    w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
