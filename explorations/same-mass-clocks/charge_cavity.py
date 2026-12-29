"""Radiation in a cavity with a DYNAMICAL wall.  Track A, D259.  Synthetic model.  hbar=c=1.
H = m_w + P^2/(2 m_w) + W(a) + J/a,   J = sum_j x_j n_j  (mode j has frequency x_j/a; 1D-type ladder x_j=pi j).
Photon-number changing (dynamical Casimir) terms are dropped; vacuum energy subtracted. a in [0.5,4] on a sine basis.
Trace charge: photons 0; wall m_w - T + W + a W'(a) (the last term is minus the wall's integrated stress)."""
import numpy as np
from numpy.polynomial.legendre import leggauss
mw, kw, a0 = 400., 300., 1.; L0, L1, N = .4, 2.6, 160
W, dW = (lambda a: kw*(a-a0)**2/2), (lambda a: kw*(a-a0))
x, w = leggauss(6*N); a = L0+(L1-L0)*(x+1)/2; w = w*(L1-L0)/2
k = np.arange(1, N+1)*np.pi/(L1-L0); S = np.sqrt(2/(L1-L0))*np.sin(np.outer(k, a-L0))
mat = lambda f: (S*(w*f))@S.T
T, W_, A_, I_ = np.diag(k*k/2/mw), mat(W(a)), mat(a*dW(a)), mat(1/a)
def state(occ, lev=0):
    J = np.pi*sum(j*n for j, n in occ.items())
    E, U = np.linalg.eigh(np.diag(np.full(N, mw))+T+W_+J*I_); u = U[:, lev]
    ev = lambda M: float(u@M@u)
    rad = J*ev(I_); full = mw-ev(T)+ev(W_)+ev(A_); nowall = mw-ev(T)+ev(W_)
    return dict(E=float(E[lev]), full=full, nowall=nowall, rad=rad, aW=ev(A_), T=ev(T), freq=[round(np.pi*j*ev(I_), 5) for j in occ])
print('state                         E       trace,all    trace,no wall stress   E_rad     <aW\'>   2<T>+<E_rad>   mode freqs')
cases = [('empty', {1: 0}, 0), ('12 photons, mode 1', {1: 12}, 0), ('6 photons, mode 2', {2: 6}, 0), ('1 photon, mode 12', {12: 1}, 0),
         ('4 mode1 + 4 mode2', {1: 4, 2: 4}, 0), ('12 mode 1, wall level 1', {1: 12}, 1), ('24 photons, mode 1', {1: 24}, 0)]
R = {}
for n, o, l in cases:
    s = R[n] = state(o, l)
    print(f"{n:26s}{s['E']:12.6f}{s['full']:13.6f}{s['nowall']:16.6f}{s['rad']:17.6f}{s['aW']:11.6f}{2*s['T']+s['rad']:13.6f}   {s['freq']}")
    assert abs(s['full']-s['E']) < 1e-6
z, b = R['empty'], R['12 photons, mode 1']
dE = b['E']-z['E']
print('swap 12x mode1 -> 1x mode12: dE=%.1e dQ=%.1e, every photon frequency x12' % (R['1 photon, mode 12']['E']-b['E'], R['1 photon, mode 12']['full']-b['full']))
print('fill with 12 mode-1 photons: dQ/dE all=%.6f, without wall stress=%.6f' % ((b['full']-z['full'])/dE, (b['nowall']-z['nowall'])/dE))
