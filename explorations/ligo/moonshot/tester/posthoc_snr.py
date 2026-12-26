"""POST-HOC: how loud is the merger in each detector? Scan of masses and spins with IMRPhenomXAS, 4 s template."""
import json, numpy as np, lal, lalsimulation as ls
import audit_gr as g
rs, S, FS = g.rs, g.S, g.FS; f = np.fft.rfftfreq(4*FS, 1/FS); b = (f > 20) & (f < 1000)
def wave(M, q, c):
    h, _ = ls.SimInspiralChooseFDWaveform(M*q/(1+q)*lal.MSUN_SI, M/(1+q)*lal.MSUN_SI, 0, 0, c, 0, 0, c, 1e8*lal.PC_SI, 0, 0, 0, 0, 0, .25, 15., 2048., 20., None, ls.IMRPhenomXAS); return h.data.data[:len(f)]
from scipy.signal.windows import tukey
out = {}
D = {d: np.fft.rfft(rs.fetch(d, 315.2, 319.2, allow=True)*tukey(4*FS, .2)) for d in g.noise}
def snr(d, h, X):
    z = np.zeros(4*FS, complex); z[:len(f)][b] = (np.conj(h)*X/S.asd[d])[b]; n = np.sqrt(2*np.sum(abs(h[b])**2/S.asd[d][b])/(4*FS)); return abs(np.fft.ifft(z)*4*FS).max()*2/(4*FS)/n
best = (0,)
for M in np.arange(68, 76, .5):
    for q in (1., 1.2):
        for c in (-.1, -.05, 0, .05, .1):
            h = wave(M, q, c); r = [snr(d, h, D[d]) for d in D]; best = max(best, (float(np.hypot(*r)), [float(x) for x in r], float(M), q, c))
print("best network", best); out["best"] = best
for d in D: print(d, "noise level at 50,100,200,400 Hz vs other detector", [round(float(np.sqrt(np.median(S.asd[d][int(4*(k-5)):int(4*(k+5))]))), 4) for k in (50, 100, 200, 400)])
json.dump(out, open("posthoc_snr.json", "w"), indent=1)
