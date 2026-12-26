"""Writes results/gr_template.csv: a GW250114-like (2,2) signal for finding the peak time and for
injections. Needs lalsuite; only has to be run once. No detector data are read."""
import os
import numpy as np
import lal, lalsimulation as ls
fs, dur = 4096, 4.0
df = 1/dur; M, q, chi = 71.4, 1.04, 0.03
h, _ = ls.SimInspiralChooseFDWaveform(M*q/(1+q)*lal.MSUN_SI, M/(1+q)*lal.MSUN_SI, 0, 0, chi, 0, 0, chi,
                                      1e8*lal.PC_SI, 0, 0, 0, 0, 0, df, 15., fs/2, 20., None, ls.IMRPhenomXAS)
n = int(fs*dur); H = np.zeros(n, complex); H[:h.data.length] = h.data.data[:n]
z = np.fft.ifft(H); z = np.roll(z, n//2 - np.argmax(abs(z))); z /= abs(z).max()
cut = z[n//2 - int(0.6*fs): n//2 + int(0.1*fs)]
np.savetxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "gr_template.csv"),
           np.c_[(np.arange(cut.size) - int(0.6*fs))/fs, cut.real, cut.imag], fmt=["%.7f", "%.6e", "%.6e"],
           delimiter=",", header="t_minus_peak_s,plus,cross", comments="")
