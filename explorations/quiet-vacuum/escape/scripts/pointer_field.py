"""1. An invariant, causal smearing can't silence pair creation (Bedingham-type coupling J A).
   2. 'Normal order at all times' gives negative particle numbers (Gundhi, Diosi, Carlesso prescription).
"""
import numpy as np
# --- 1. g(x) = theta(t) theta(tau^2) e^{-tau/a}: invariant and inside the future cone.
# Fourier transform at timelike p with p^2 = s, from the tube p -> p + i eps, in the frame p=(E,0):
# g~(E) = int_0^inf dtau tau^3 f(tau) int 4 pi sinh^2(u) e^{i E tau cosh u} du
#       = -(4 pi) int tau^3 f(tau) K_1(-i E tau)/(-i E tau) ... done by analytic continuation E -> i kappa
from scipy.special import kv
from scipy.integrate import quad
# int_0^inf sinh^2 u e^{-y cosh u} du = K_1(y)/y
def gt(E, a=1., n=400000, L=60.):
    # rotate tau -> i tau' is not needed: use y = -iE tau and rotate the contour tau = i t (E>0) for analytic f
    t = (np.arange(n)+.5)*L/n/E; tau = 1j*t           # e^{-tau/a} -> e^{-i t/a}, K_1(E t) decays
    y = E*t
    return np.sum(tau**3*np.exp(-tau/a)*4*np.pi*kv(1, y)/y)*1j*(t[1]-t[0])
print("|g~|^2 at pair energies E (units 1/a):", {E: float(f"{abs(gt(E))**2:.3e}") for E in (.5, 1., 2., 5., 20.)})
print("never zero, so every boosted copy adds the same rate. Rate up to rapidity Y grows like")
print("  volume of the hyperboloid pi(sinh 2Y - 2Y):", [round(float(np.pi*(np.sinh(2*Y)-2*Y)), 1) for Y in (1, 2, 4, 8)])
# --- 2. one oscillator with noise on x^2: dV/dt from drift + kicks p -> p - 2 sqrt(D) x dW
D, w, dt, T = .02, 1., 1e-3, 5.
def evolve(V):
    for _ in range(int(T/dt)):
        A = np.array([[0, w], [-w, 0]]); V = V + dt*(A@V+V@A.T); V[1, 1] += dt*4*D*V[0, 0]
    return V
num = lambda V: (V[0, 0]+V[1, 1])/2 - .5
vac = num(evolve(np.eye(2)/2))
best = min(((num(evolve(np.array([[np.cosh(2*r)+np.sinh(2*r)*np.cos(t), np.sinh(2*r)*np.sin(t)],
        [np.sinh(2*r)*np.sin(t), np.cosh(2*r)-np.sinh(2*r)*np.cos(t)]])/2)) - vac), r, t)
        for r in (.005, .01, .02, .04, .08) for t in np.linspace(0, 2*np.pi, 13)[:-1])
print(f"vacuum really gains {vac:.4f} quanta; the prescription reports 0")
print(f"for a slightly squeezed start it reports {best[0]:.2e} quanta (r={best[1]}, angle={best[2]:.2f}): negative")
