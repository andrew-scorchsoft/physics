"""D259 track B. Is the massless pole made by loops? Two solvable large-N models, no mediator kinetic term.
A: 2+1 O(N) phi^6 at the Bardeen-Moshe-Bander coupling (scale Goldstone).
B: 3+1 four-fermion model with naive lattice fermions (chiral Goldstone). Units: lattice spacing 1."""
import numpy as np
from scipy.integrate import quad

print("A. phi^6, 2+1 dimensions, lambda=(4 pi)^2, m=1")
m = 1.0
def bubble(p):                       # Feynman-parameter integral, not the arctan formula
    return quad(lambda x: 1/(8*np.pi*np.sqrt(m*m + x*(1-x)*p*p)), 0, 1)[0]
def bubble_direct(p, n=160):         # direct 3D momentum integral, split at Q (independent of the parameter trick)
    x, w = np.polynomial.legendre.leggauss(n)
    t = (x+1)/2; q = t/(1-t); wq = w/2/(1-t)**2     # q in [0,inf)
    Q, C = np.meshgrid(q, x, indexing='ij')
    # symmetric routing q +- p/2, integrate over angle
    f = 1/((Q**2+p*p/4+m*m)**2-(Q*p*C)**2)
    return (wq*q**2*(f@w)).sum()/(4*np.pi**2)
lam, rho = (4*np.pi)**2, -m/(4*np.pi)
print(" gap equation lambda rho^2 - m^2 =", lam*rho**2-m*m)
print("   p     kernel K=1/(2B)+lambda rho   K/p^2    (pi/3m=%.6f)   B check"%(np.pi/3/m))
for p in (0.02, 0.05, 0.1, 0.3, 1.0):
    K = 1/(2*bubble(p))+lam*rho
    print("%5.2f  %18.10f %14.7f %18.1e"%(p, K, K/p**2, bubble_direct(p)/bubble(p)-1))
for off in (-0.05, 0.05):
    print(" U'' shifted by %+.0f%%: K(0)=%.4f (pole gone)"%(100*off, 1/(2*bubble(1e-9))+(1+off)*lam*rho))

print("\nB. four-fermion model, naive fermions, 3+1 Euclidean lattice, per trace-and-colour factor")
def kernels(M, L, Lt=None):
    q = 2*np.pi*(np.arange(L)+.5)/L
    s = np.sin(q)
    S = np.meshgrid(s, s, s, s, indexing='ij')
    D = sum(x*x for x in S)+M*M
    gap = (1/D).mean()               # equals 1/g by the gap equation
    out = []
    for n in range(0, L//4+1):
        Dp = np.roll(D, -n, 0); Sp0 = np.roll(S[0], -n, 0)
        dot = S[0]*Sp0+S[1]**2+S[2]**2+S[3]**2
        P = ((dot+M*M)/(D*Dp)).mean(); Sg = ((dot-M*M)/(D*Dp)).mean()
        diff = .5*((Sp0-S[0])**2/(D*Dp)).mean()
        out.append((2*np.pi*n/L, gap-P, gap-Sg, diff))
    return np.array(out)
for M in (0.2, 0.4, 0.8):
    L = 48
    k = kernels(M, L); ph = 2*np.sin(k[:, 0]/2)
    print(" M=%.1f L=%d: Gamma_pi(0)=%.1e, Gamma_sigma(0)=%.5f, identity error %.1e"%(M, L, k[0,1], k[0,2], abs(k[:,1]-k[:,3]).max()))
    print("   Gamma_pi/k^2 at k=%s: %s"%(np.round(k[1:4,0],3), np.round(k[1:4,1]/ph[1:4]**2, 6)))
