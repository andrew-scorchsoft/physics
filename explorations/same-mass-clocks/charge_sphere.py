"""G43 sphere: does the vibration change the mean trace charge at fixed energy?  Track A, D259.  Synthetic model.
Nonlinear radial Lagrangian shells, pressure-only solid, free surface.  R=rho0=c_s=1.  P=(rho^g-1)/g.
Charge defect Q-Mc^2 = -(2T + 3 sum P V) must average to zero; Q-H uses the same scaling derivative."""
import numpy as np
from math import pi
def run(n, g, amp=.004, K=50, periods=40):
    r = np.linspace(0, 1, K+1); V0 = 4*pi/3*np.diff(r**3); m = V0.copy()
    mn = np.r_[0, .5*(m[1:]+m[:-1]), .5*m[-1]]
    j1 = lambda x: np.sin(x)/x**2-np.cos(x)/x
    v = np.zeros(K+1); v[1:] = amp*j1(n*pi*r[1:])/j1(n*pi)
    P = lambda r: ((V0/(4*pi/3*np.diff(r**3)))**g-1)/g
    def F(r): p = P(r); return np.r_[0, 4*pi*r[1:-1]**2*(p[:-1]-p[1:]), 4*pi*r[-1]**2*p[-1]]
    e0 = .5*np.sum(mn*v*v); dt = .2/K; nT = int(round(periods*2/n/dt)); f = F(r); d = []; R = []
    for i in range(nT):
        vh = v+.5*dt*np.r_[0, f[1:]/mn[1:]]; r = r+dt*vh; f = F(r); v = vh+.5*dt*np.r_[0, f[1:]/mn[1:]]
        d.append(-(np.sum(mn*v*v)+np.sum(r*f))); R.append(r[-1])
    V = 4*pi/3*np.diff(r**3); U = np.sum(V0*((V0/V)**(g-1)/(g*(g-1))+V/V0/g-1/(g-1)))
    d = np.array(d); R = np.array(R); hann = lambda y: float(np.average(y, weights=np.hanning(len(y))**2)); e1 = .5*np.sum(mn*v*v)+U
    M = m.sum()
    q1 = amp/(n*pi)
    return dict(n=n, gamma=g, energy_drift=e1/e0-1, mean_defect_over_E0=hann(d)/e0, mean_defect_half=hann(d[:nT//2])/e0,
                swing_over_E0=np.abs(d).max()/e0, swing_vs_9Mq=np.abs(d).max()/(9*M*q1) if n == 1 else None, mean_radius_shift_over_q2=(hann(R)-1)/q1**2)
for n, g in ((1, 2.), (1, 5.), (2, 2.), (2, 5.)):
    print({k: (round(float(v), 6) if v is not None else None) for k, v in run(n, g).items()})
# benchmark numbers
c, G = 299792458., 6.67430e-11; M, R, cs, v = 10., .1, 5000., .01; s = cs/c; q = v*R/(pi*cs)
print('k=0 trace swing/M c^2 = 9 s^2 q/R = %.4e ; radiative amplitude (x 2/3) = %.4e ; pluck/Mc^2 = %.4e' % (9*s*s*q/R, 6*s*s*q/R, .75*M*v*v/(M*c*c)))
