"""Stage 1 audit of return_search.py with separately written code. Off-source strain only.
Needs LIGO_CACHE to hold the off-source pieces (return_search.py downloads them if missing)."""
import os, sys, json
import numpy as np
from scipy.signal import welch, butter, sosfilt
from scipy.stats import chi2 as chi2dist
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import return_search as rs
FS = 4096
noise = {d: [rs.fetch(d, *o) for o in rs.OFF] for d in ("H1", "L1")}
S = rs.Search(noise); out = {}
rng = np.random.default_rng(1)
import qnm
for n in (0, 1):
    w = qnm.modes_cache(s=-2, l=2, m=2, n=n)(a=0.6725)[0]; print("Kerr mode 22%d" % n, w, "script", rs.MODES[n])

# 1. noise spectrum: my own Welch median, one-sided, physical units (strain*1e21)^2/Hz
psd = {}
for d in noise:
    ps = [welch(x, FS, "hann", 4*FS, 2*FS, average="median", detrend="constant")[1] for x in noise[d]]
    f = np.arange(ps[0].size)/4; psd[d] = np.mean(ps, 0)
    r = S.asd[d]*2/FS/psd[d]; b = (f > 25) & (f < 1000)
    print(d, "script PSD / mine: median %.3f, 5-95%% %.3f-%.3f" % (np.median(r[b]), *np.percentile(r[b], [5, 95])))

# 2. is SNR 45 really 45? (a) frequency integral with my PSD; (b) spread and mean of a matched filter on noise
def rho(d, a, lo=20, hi=1000):
    A = np.fft.rfft(a)/FS; f = np.fft.rfftfreq(len(a), 1/FS); b = (f > lo) & (f < hi)
    return np.sqrt(4*np.sum(abs(A[b])**2/psd[d][b])*FS/len(a))
zero = {d: np.zeros(4*FS) for d in noise}; tot, totw, tot0 = [], [], []
for i in range(200):
    st = rng.bit_generator.state; a = S.fake(rng, zero, 45.0); rng.bit_generator.state = st; b = S.fake(rng, zero, 0.0)
    e = {d: a[d] - b[d] for d in a}
    tot.append(np.sqrt(sum(rho(d, e[d])**2 for d in e))); totw.append(np.sqrt(sum(rho(d, e[d], 20, 1900)**2 for d in e)))
    tot0.append(np.sqrt(sum(rho(d, b[d])**2 for d in b)))
print("nominal 45: my integral 20-1000 Hz mean %.2f (min %.2f max %.2f); 20-1900 Hz mean %.2f; GR nominal 80: %.2f" % (np.mean(tot), min(tot), max(tot), np.mean(totw), np.mean(tot0)))
mf = []                                         # matched filter in band on real noise: should have unit spread
for i in range(1500):
    s = 0; nrm = 0
    for d in noise:
        x = noise[d][rng.integers(2)]; j = rng.integers(0, len(x) - 4*FS); w = np.hanning(4*FS)
        X = np.fft.rfft(w*(x[j:j + 4*FS] - x[j:j + 4*FS].mean()))/FS; E = np.fft.rfft(e[d])/FS; f = np.fft.rfftfreq(4*FS, 1/FS); b = (f > 20) & (f < 1000)
        s += 4*np.sum((np.conj(E)*X).real[b]/psd[d][b])/4        # the return sits where the window is 1
    mf.append(s/45)
print("matched filter for the '45' return on pure noise: spread %.3f (1 = correct normalisation)" % np.std(mf))

# 3. time-domain whitening: chi2 per degree of freedom in noise windows, and against an empirical covariance
for d in noise:
    W = S.proj[d][0]; c = []; Y = []
    for x in noise[d]:
        y = rs.filt(x)[2*FS:]
        for j in range(0, len(y) - S.n, S.n): c.append(np.sum(W(y[j:j + S.n])**2)); Y.append(W(y[j:j + S.n]))
    Y = np.array(Y); ev = np.linalg.eigvalsh(np.cov(Y.T)); print(d, "windows %d chi2/dof mean %.3f median %.3f 95%% %.3f max %.3f; whitened var per sample %.3f-%.3f" % (len(c), np.mean(c)/S.n, np.median(c)/S.n, np.percentile(c, 95)/S.n, max(c)/S.n, *np.percentile(Y.var(0), [5, 95])))

# 4. the statistic rebuilt: least squares by a covariance measured directly in the time domain (no PSD, no floor, not Toeplitz)
class Mine:
    """Covariance measured directly from about 6,000 real noise windows, dropping the loudest 1%."""
    def __init__(self):
        self.n, self.i0 = S.n, S.i0; self.Ci = {}
        for d in noise:
            Y = []
            for x in noise[d]:
                y = sosfilt(butter(8, 25/(FS/2), "high", output="sos"), x)[2*FS:]
                Y += [y[k:k + self.n] for k in range(0, len(y) - self.n, self.n)]
            Y = np.array(Y); r = (Y**2).sum(1); Y = Y[r < np.percentile(r, 99)]; C = Y.T @ Y/len(Y)
            self.Ci[d] = np.linalg.inv(C)*(1 - (self.n + 1)/len(Y))
    def stat(self, data, ip=None):
        tot = {}
        for d in data:
            p = S.peak(d, data[d]) if ip is None else ip[d]
            y = rs.filt(data[d])[p + self.i0:][:self.n]; Ci = self.Ci[d]
            def fit(A): 
                M = A.T @ Ci @ A; b = A.T @ Ci @ y; return b @ np.linalg.solve(M, b)
            b0 = fit(S.base)
            for k, A in S.tmpl.items(): tot[k] = tot.get(k, 0) + fit(np.c_[S.base, A]) - b0
        k = max(tot, key=tot.get); return np.sqrt(max(tot[k], 0)), k
M = Mine()
def segs():
    o = {}
    for d in noise:
        x = noise[d][rng.integers(2)]; i = rng.integers(0, len(x) - 4*FS); o[d] = x[i:i + 4*FS]
    return o
for s in (0, 10, 45):
    a, b = [], []
    for i in range(60):
        D = S.fake(rng, segs(), s); a.append(S.run(D)["stat"]); b.append(M.stat(D)[0])
    a, b = np.array(a), np.array(b); print("SNR %2d: script stat median %.2f, mine %.2f, ratio %.3f +- %.3f, corr %.3f" % (s, np.median(a), np.median(b), np.mean(b/a), np.std(b/a), np.corrcoef(a, b)[0, 1]))

# 5. noise distribution: fresh trials, real noise and ideal Gaussian noise with the same spectrum; peak finder accuracy
st = np.array([S.run(S.fake(rng, segs(), 0))["stat"] for _ in range(2000)])
def gauss():
    o = {}
    for d in noise:
        P = psd[d].copy(); P[:40] = P[40]; F = (rng.normal(size=P.size) + 1j*rng.normal(size=P.size))*np.sqrt(P*FS*4*FS/4); o[d] = np.fft.irfft(F)
    return o
sg = np.array([S.run(S.fake(rng, gauss(), 0))["stat"] for _ in range(1000)])
print("noise-only fresh: p1,5,50,95,99,max", np.round(np.r_[np.percentile(st, [1, 5, 50, 95, 99]), st.max()], 2)); print("ideal Gaussian  :                 ", np.round(np.r_[np.percentile(sg, [1, 5, 50, 95, 99]), sg.max()], 2))
