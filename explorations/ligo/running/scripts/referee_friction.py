"""Two attacks on the headline.
1. A classical record that leaves the ground state alone: watch the lowering operator instead of the position.
   Theorem 1 then limits (Up + Down)/2, not Up. With extra friction Up can be zero for any loss kernel.
2. How the bulk-motion factor (4/15)(v/c)^4 changes with the direction in which jitter is measured."""
import numpy as np
from referee_numbers import rows, products, QMAX

n = 40
a = np.diag(np.sqrt(np.arange(1, n)), 1)
x = (a + a.T) / np.sqrt(2)
H = np.diag(np.arange(n) + .5)


def run(Ls, t=6.0, dt=.002):
    r = np.zeros((n, n), complex); r[0, 0] = 1
    def f(r):
        d = -1j * (H @ r - r @ H)
        for L in Ls:
            M = L.conj().T @ L
            d += L @ r @ L.conj().T - (M @ r + r @ M) / 2
        return d
    e = []
    for i in range(int(t / dt)):
        k1 = f(r); k2 = f(r + dt / 2 * k1); k3 = f(r + dt / 2 * k2); k4 = f(r + dt * k3)
        r = r + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return np.trace(H @ r).real - .5


kap = .1
# Homodyne record of L: dY = <L + L+> dt + dW. Same signal sqrt(2 kap) <x> in both cases.
Lx, La = np.sqrt(kap / 2) * x, np.sqrt(kap) * a
psi = np.zeros(n); psi[0] = 1; psi[1] = .3; psi /= np.linalg.norm(psi)
sig = [psi @ (L + L.T) @ psi for L in (Lx, La)]
print(f"record's signal with unit white noise: watch x {sig[0]:.4f}, watch a {sig[1]:.4f} (equal)")
print(f"energy gained from the ground state in t = 6: watch x {run([Lx]):.4f} (kap t/4 = {kap*6/4:.4f}), watch a {run([La]):.1e}")
up = [abs(L[1, 0])**2 for L in (Lx, La)]; dn = [abs(L[0, 1])**2 for L in (Lx, La)]
print(f"(Up + Down)/2: watch x {(up[0]+dn[0])/2:.4f}, watch a {(up[1]+dn[1])/2:.4f}; least allowed by the trade-off {kap/4:.4f}")

print("\nFriction that would hide the kicks: Down - Up >= 2X/q")
for name, (w, g), lim in rows:
    lv, an, be, A = products(w, g)
    print(f"  {name:21s} any N {2*an/QMAX:.1e}/s, level N {2*lv/QMAX:.1e}/s, GR's own {2*A:.1e}/s")

z = np.linspace(-1, 1, 200001)
s4 = (1 - z**2)**2
al = 3 * np.mean(z**2 * s4) / np.mean(s4); ac = 3 * np.mean((1 - z**2) / 2 * s4) / np.mean(s4)
print(f"\nJitter from the wave part of rho v v, relative to the all-direction average: along v {al:.2f}, across v {ac:.2f}")
f = 4 / 15 * (3.698e5 / 2.998e8)**4 * 1.5
print(f"motion factor for the wave part: 10^{np.log10(f):.1f}; 10^15.9 becomes 10^{15.9+np.log10(f*al):.1f} to 10^{15.9+np.log10(f*ac):.1f}")
