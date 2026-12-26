"""An explicit way out: a ground state with a rest frame and a responding record.

Matter: phi'' + g phi' - phi_xx + m^2 phi = noise, a field in a cold medium.
Record: z = response to phi through R = dG/dt, G the retarded function of phi.
Every number below follows from the 2x2 matrix M(E,k) of spectra of (phi, z).
"""
import numpy as np
g, m = 0.8, 1.0
E = np.linspace(-12, 12, 4801); k = np.linspace(-12, 12, 401)
EE, KK = np.meshgrid(E, k, indexing="ij")
G = 1/(KK**2 + m**2 - EE**2 - 1j*g*EE)
S = np.where(EE > 0, 2*g*EE*abs(G)**2, 0)          # ground state: E >= 0 only
R = -1j*EE*G                                       # response of z
X = np.where(EE > 0, 1j*R, 0)                      # <z phi>
Z = abs(EE)/g                                      # noise of z: even in (E,k)
print("smallest det M, scaled (0 = just allowed):",
      np.min((S*Z - abs(X)**2)/(1e-300 + S*Z + abs(X)**2)))
c = np.where(EE > 0, X, -np.conj(X[::-1, ::-1]))   # [z,phi]: E>0 from <z phi>, E<0 from -<phi z>
print("[z,phi] equals i*R everywhere:", np.nanmax(abs(c - 1j*R)[EE != 0]) < 1e-12)
print("z classical, <zz> even:", np.allclose(Z, Z[::-1, ::-1]))
sp = (EE > 0) & (abs(KK) > EE)
print("matter spectrum outside the light cone (share):", S[sp].sum()/S.sum())
# Causality of R in x-space. Closed form: G = exp(-g t/2) J0(M s)/2 inside |x|<t.
# Test it by solving the lattice equation with a kick at t=0.
dx, dt = 0.02, 0.01; x = np.arange(-6, 6+dx/2, dx); u = np.zeros_like(x); v = np.zeros_like(x)
v[len(x)//2] = 1/dx
for _ in range(int(3/dt)):
    lap = (np.roll(u, 1) - 2*u + np.roll(u, -1))/dx**2
    v = (v*(1-g*dt/2) + dt*(lap - m**2*u))/(1+g*dt/2); u = u + dt*v
from scipy.special import j0
M = np.sqrt(m**2 - g**2/4); ins = abs(x) < 2.5
ex = .5*np.exp(-g*3/2)*j0(M*np.sqrt(9 - x[ins]**2))
sm = np.convolve(u, np.ones(11)/11, "same")
print("G(t=3) inside cone, max error vs closed form: %.3f of peak" % (abs(sm[ins]-ex).max()/ex.max()))
print("G(t=3) for |x|>3.3, largest value: %.1e" % abs(u[abs(x) > 3.3]).max())
