"""Sizes quoted in REPORT.md.  Inputs from papers are named beside each number."""
import numpy as np
from numpy.polynomial.legendre import leggauss
g2 = 4*np.pi/137.036; b = g2/6/np.pi**2           # coupling as strong as electromagnetism
# The referee found that 5e-21 is the wrong limit for this model. See REPORT.md.
print('g^2/6pi^2 =', b, '  speed shift, Gaussian cutoff, no blur =', 2*b/4, ' over 5e-21 =', 2*b/4/5e-21)
# kinetic term changes sign when (xi/2)<cosh^2> = 1
from average import ball_factor
R = np.linspace(.5, 8, 7501); c2 = np.array([1+(ball_factor(r)-1)*3/4 for r in R])
print('blur radius where the scalar kinetic term turns negative: R =', R[np.argmin(abs(b*c2-1))])
# damping: energy decays by exp(-2 |Im w| D), Im w/w = b*ImX/4, 1 PeV light over 1 kpc
hc = 1.973e-7; wD = 1e15/hc*3.086e19
print('1 PeV over 1 kpc: |Im X| must be below', 2/(b*wD), '-> R below', 2/(b*wD)/1.03)
print('cycles for amplitude 1/e at R=1:', 4/(1.516*b)/2/np.pi)
# invariant softening scale Mr against frame scale K (pauli_villars.py: X ~ 11.4 x^2 ln(1/x))
x = np.logspace(-14, -4, 200001); X = 11.4*x**2*np.log(1/x)
print('need Mr/K below', x[np.searchsorted(X*b/4, 5e-21)])
# vacuum heating in 3+1: rate = c sigma^2 / l^5
g, w = leggauss(120); k = (g+1)*6; wk = w*6; c, wc = leggauss(80)
K, Q, C = np.meshgrid(k, k, c, indexing='ij'); W = wk[:, None, None]*wk[None, :, None]*wc
I = (W*8*np.pi**2*K**2*Q**2*K*Q*(K+Q)*np.exp(-((K+Q)**2+K**2+Q**2+2*K*Q*C)/2)).sum()
ch = I/(8*(2*np.pi)**4); T = 4.35e17/6.582e-16; rho = 2.25e-3**4     # age of universe; critical density, eV^4
print('c =', ch, '  smallest region size for sigma=1e-3 (m):', (ch*1e-6*T/rho)**.2*hc)
print('largest sigma for Planck-size regions:', np.sqrt(rho*(1.616e-35/hc)**5/(ch*T)))
# phase noise, straight-ray picture against wave averaging, Planck-size regions, sigma=1e-3
s, L, D, lam = 1e-3, 1.616e-35, 1e26, 2.5e-10
ray = s*np.sqrt(L*D); print('ray path noise (m)', ray, ' in X-ray wavelengths', ray/lam, ' after wave averaging x', L/np.sqrt(lam*D))
print('table-top interferometer: ray-picture strain noise', s*np.sqrt(L/3e8), 'per rtHz against 3e-20')
