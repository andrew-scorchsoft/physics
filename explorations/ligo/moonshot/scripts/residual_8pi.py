"""Could a waveform fit hide the return expected for alpha = 8 pi (delay 9.9 ms)?

NOT part of verify.py: needs lalsuite. No detector data are read here.
We add a stand-in echo of SNR `target` to a GW250114-like signal of SNR 80, let an ordinary
black hole waveform (IMRPhenomXAS: total mass, mass ratio, common spin, time, phase, amplitude)
fit the sum as well as it can, and ask what SNR is left over.
The real residual was at most 6.86 at 90% (arXiv:2509.08099, supplement, residuals test).
The echo shape is a stand-in: a burst passed through a smooth barrier that opens above 184 Hz and
is half open near 250 Hz, as arXiv:2610.12429 describes. We vary the shape to see if it matters."""
import csv, os
import numpy as np
from scipy.optimize import minimize
import lal, lalsimulation as ls

DF, FMIN, FMAX = 0.5, 20.0, 1024.0
f = np.arange(0, FMAX + DF, DF); band = f >= FMIN
ser = lal.CreateREAL8FrequencySeries("psd", lal.LIGOTimeGPS(0), 0, DF, lal.SecondUnit, len(f))
ls.SimNoisePSDaLIGO175MpcT1800545(ser, 10.0); S = ser.data.data.copy(); S[S <= 0] = np.inf
S[~band] = np.inf
inner = lambda a, b: 4*DF*np.sum(np.conj(a)*b/S)


def wave(M, q, chi):
    m1, m2 = M*q/(1+q)*lal.MSUN_SI, M/(1+q)*lal.MSUN_SI
    h, _ = ls.SimInspiralChooseFDWaveform(m1, m2, 0, 0, chi, 0, 0, chi, 1e8*lal.PC_SI, 0, 0, 0, 0, 0,
                                          DF, FMIN, FMAX, FMIN, None, ls.IMRPhenomXAS)
    d = np.zeros(len(f), complex); n = min(len(f), h.data.length); d[:n] = h.data.data[:n]
    return d


def best_overlap(d, h):
    """max over time and phase of <d,h>/|h|, on a fine time grid."""
    z = np.conj(h)*d/S; n = 1 << 14
    x = np.abs(np.fft.ifft(z, n))*n*4*DF
    return x.max()/np.sqrt(inner(h, h).real)


def main():
    h0 = wave(71.4, 1.04, 0.03); h0 = h0*80/np.sqrt(inner(h0, h0).real)
    # time of the peak of h0, so the echo can be placed 9.9 ms after it
    n = 1 << 15; t = np.arange(n)/(n*DF); td = np.fft.ifft(np.where(band, h0, 0), n)
    tp = t[np.argmax(abs(td))]
    rows = []
    for p in (0, 1, 2, 3):
        for w in (15., 30.):
            for phase in (0, np.pi/2, np.pi, 3*np.pi/2):
                amp = np.where(f > 184, 1/np.sqrt(1 + np.exp(-(np.maximum(f, 1) - 250)/w)), 0)*np.maximum(f, 1)**(-float(p))
                # ringing: phase of a resonance at 250 Hz with a 4.1 ms decay
                res = np.exp(1j*np.arctan2(f - 250, 1/(2*np.pi*4.1e-3)))
                e = amp*res*np.exp(-2j*np.pi*f*(tp + 9.886e-3) + 1j*phase)
                for target in (50.,):
                    e1 = e*target/np.sqrt(inner(e, e).real); d = h0 + e1; dd = inner(d, d).real
                    cost = lambda x: -best_overlap(d, wave(x[0], 1 + abs(x[1]), np.clip(x[2], -.95, .95)))
                    best = min((minimize(cost, x0, method="Nelder-Mead", options=dict(maxiter=160, xatol=1e-2, fatol=1e-2))
                                for x0 in ([71.4, .04, .03], [66, .3, -.3], [76, .3, .4])), key=lambda r: r.fun)
                    left = np.sqrt(max(dd - best.fun**2, 0))
                    rows.append([p, w, round(phase, 2), target, round(left, 1), *np.round(best.x, 3)])
                    print(rows[-1], flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "residual_8pi.csv"), "w", newline="") as g:
        c = csv.writer(g, lineterminator="\n"); c.writerow("spectral_slope barrier_width_hz phase echo_snr snr_left M q_minus_1 chi".split()); c.writerows(rows)


if __name__ == "__main__":
    main()
