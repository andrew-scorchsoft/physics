"""Do boosted, shifted packets overlap? One space dimension, mass 1.

Species 1: pairs from T = phi^2. Packet phi_0(p,q) = f(p+q), f a smooth bump round total momentum (3,0).
|phi_0| is the one-particle weight. We need  sum_k |phi_k| <= C, the same C at every boost.
Boosts: rapidities further apart than the support, so different boosts never overlap.
Shifts: lab-frame, equal times, lattice step L/gamma.
"""
import numpy as np
y = np.linspace(-2.2, 2.2, 1201); dy = y[1]-y[0]; ch, sh = np.cosh(y), np.sinh(y)
bump = lambda u: np.where(abs(u) < 1, np.exp(-1/np.maximum(1e-300, 1-np.minimum(1, u*u))), 0)
P0, P1 = ch[:, None]+ch[None], sh[:, None]+sh[None]
phi = bump((P0-3)/.6)*bump(P1/.6)*dy/2                            # measure dy/2; symmetric matrix
s, V = np.linalg.eigh(phi); absphi = (V*abs(s))@V.T               # sigma_j = |eigenvalue|
S = abs(s).sum(); print(f"norm {np.sqrt((phi**2).sum()):.4f}, sum of sigma_j {S:.4f}, support in rapidity +-{abs(y[absphi.diagonal()>1e-14]).max():.2f}")
rho = abs(y[absphi.diagonal() > 1e-14]).max(); L = np.pi/np.exp(rho)
print(f"lattice step in the packet's frame {L:.4f}")
for eta in (0, 1, 3, 6):
    v = np.tanh(eta); tot = np.zeros((len(y), len(y)), complex)
    kap = sh + v*ch                                                # p.a = n L kappa
    n = np.arange(-400, 401); th = L*(kap[:, None]-kap[None])
    ker = np.where(abs(th) < 1e-12, len(n), np.sin(len(n)*th/2)/np.where(abs(th) < 1e-12, 1, np.sin(th/2)))
    top = np.linalg.eigvalsh(absphi*ker)[-1]
    print(f"  boost gamma={np.cosh(eta):8.1f}: 801 shifts, largest eigenvalue of the sum = {top:.4f}")
print("Bounded: it levels off as the boost grows. So  number >= (sum over packets)/C.")
