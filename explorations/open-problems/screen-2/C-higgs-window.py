"""Q0883: do the late-2026 gravitational-path-integral arguments for the weak
gravity conjecture bound the charge Z of a Higgs field?  (estimates, order one)

Model: Saraswat, arXiv:1608.06951. Two U(1)s, coupling e, Higgs of charge (Z,1)
with vev v. The massless photon has coupling e/sqrt(Z^2+1). Its unit monopole is
Z monopoles of B and one antimonopole of A joined by flux tubes of tension 2 pi v^2.
Cavity radius r0 = sqrt(pi)/(e_eff M), M = G^(-1/2): arXiv:2612.02568, eq. for r_0.

Window: heavy photon invisible at r0 (mV r0 > 1), yet the monopole is wider than r0.
Probe test: in the unit-flux throat a wrapped constituent feels a magnetic pull worth
sqrt(pi) M/e (its share, 1/Z, of the extremal mass), less the tube's pull 2 pi v^2 r0.
The throat is unstable to constituents if what is left exceeds the constituent's mass.
Not computed: finite walls, back-reaction, or a unit-flux filling of a single wall.
"""
from math import pi, sqrt

print("   Z      e     v/M    mV*r0   L/r0  M_comp/M_ext  tube/magnetic pull")
for Z, e in ((20, .04), (100, .009), (1000, 9e-4)):
    vlo, vhi = 1/Z**2, e                      # v < cutoff < e M ;  Z e < 1
    for f in (.0, .5, 1.):
        v = vlo**(1-f)*vhi**f
        s = sqrt(Z*Z+1)
        r0 = sqrt(pi)*s/e
        mV = sqrt(2)*e*v*s
        L = sqrt(Z)/(2*e*v)                   # minimum of Z^2 pi/(2 e^2 L) + 2 pi Z v^2 L
        field = 4*pi*Z*v*v*L                  # energy at that minimum (constituent masses extra)
        print(f"{Z:5d} {e:7.4f} {v:8.1e} {mV*r0:7.1f} {L/r0:7.1f} {field/(r0):10.3f}"
              f" {2*pi*v*v*r0/(sqrt(pi)/e):12.1e}")
