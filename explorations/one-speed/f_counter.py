"""D269 breaker. Two bits per site, equal steps, positive T, yet two top speeds.

Species A and B are Ising spins. A couples with Ka along t and Kb along x; B the other way
round. Rotating the lattice by 90 degrees AND swapping A with B is an exact symmetry.
sinh(2Ka)sinh(2Kb)=1 puts both at criticality (massless). Onsager: sinh(E/2)=v sin(k/2),
v=sinh(2Kx), so v_A*v_B=1 and v_A/v_B is free."""
import numpy as np
from numpy.linalg import eigvalsh
def T(L, Kt, Kx):
    n = 1 << L; s = np.arange(n)
    sp = 1 - 2*((s[:, None] >> np.arange(L)) & 1)
    V = np.exp(0.5*Kx*(sp*np.roll(sp, 1, 1)).sum(1))
    M = np.exp(Kt*(sp @ sp.T))
    return V[:, None]*M*V[None, :]
Ka = 0.7; Kb = 0.5*np.arcsinh(1/np.sinh(2*Ka))
print("Ka, Kb =", Ka, round(Kb, 5), " predicted v_A, v_B =", np.sinh(2*Kb), np.sinh(2*Ka))
# rotation check: Z_A(Lx,Lt)=Z_B(Lt,Lx)
Z = lambda Lx, Lt, Kt, Kx: np.trace(np.linalg.matrix_power(T(Lx, Kt, Kx), Lt))
print("Z_A Z_B on 4x6 vs 6x4:", Z(4,6,Ka,Kb)*Z(4,6,Kb,Ka), Z(6,4,Ka,Kb)*Z(6,4,Kb,Ka))
for L in (6, 8, 10):
    r = []
    for Kt, Kx in ((Ka, Kb), (Kb, Ka)):
        w = eigvalsh(T(L, Kt, Kx)); e = -np.log(w[::-1]/w[-1])
        r.append(e[1]*L/(2*np.pi/8))           # spin gap = 2 pi v/(8L)
        assert w[0] > 0
    print(f"L={L}: T>0; speeds from gap A {r[0]:.4f}  B {r[1]:.4f}  ratio {r[1]/r[0]:.3f} (exact {np.sinh(2*Ka)**2:.3f})")
# spontaneous breaking: extra axis label z in {0,1}; coupling K(1+kap*d_z,mu*d_z',mu) s s'
def Tssb(L, K, kap, J):
    n = 4**L; idx = np.arange(n); d = (idx[:, None] // 4**np.arange(L)) % 4
    s = 1 - 2*(d & 1); z = d >> 1
    f0 = (z == 0)*1.; f1 = (z == 1)*1.
    V = np.exp(0.5*((K*s*np.roll(s,1,1)*(1+kap*f1*np.roll(f1,1,1))) + J*(z == np.roll(z,1,1))).sum(1))
    M = np.exp(K*(s @ s.T) + K*kap*((s*f0) @ (s*f0).T) + J*(f0@f0.T + f1@f1.T))
    return V[:, None]*M*V[None, :]
w = eigvalsh(Tssb(4, 0.3, 0.8, 1.0)); print("symmetry-breaking model, L=4: min eigenvalue/max =", w[0]/w[-1], "(>0)")
