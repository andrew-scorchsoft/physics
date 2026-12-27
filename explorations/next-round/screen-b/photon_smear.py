"""T01-08. Does the 1/m^2 term survive if the graviton pole is kept and smeared?

Graviton exchange between photons carries a loop form factor F(-p^2) = 1 + a*phi(p^2/m^2).
phi obeys phi = -(p^2) * Int ds rho(s)/(s (s+p^2)), rho -> 1 at large s, zero below 4m^2.
The exact rho for the electron loop is NOT used. We try three threshold shapes instead,
because the scaling needs only that rho is bounded. The sign of a is left out.
"""
import numpy as np
from scipy.integrate import quad

def phi(p, m, n):
    # s = 4m^2/u, u in (0,1)
    g = lambda u: (1-u)**(n/2)/(4*m*m + u*p*p)
    return p*p*quad(g, 0, 1, limit=400, points=[min(.5, 4*m*m/(p*p))])[0]

for D, a in ((5, 1.5), (6, 2.0), (7, 2.5)):
    # test wave function p^a (1-p)^2 on 0<p<1 (cut-off M=1); a>1 makes the pole integrable
    print(f"D = {D}, wave function p^{a}(1-p)^2")
    for n in (1, 3, 5):
        out = []
        for m in (1e-1, 1e-2, 1e-3, 1e-4):
            w = lambda lp: np.exp(lp)*np.exp(a*lp)*(1-np.exp(lp))**2*phi(np.exp(lp), m, n)/np.exp(2*lp)
            sm = quad(w, np.log(1e-9), 0, limit=600)[0]
            norm = quad(lambda p: p**a*(1-p)**2, 0, 1)[0]
            fwd = 1/(4*m*m)*quad(lambda u: (1-u)**(n/2), 0, 1)[0]
            out.append(f"{sm/norm:8.2f} vs {fwd:9.1e}")
        print(f"  threshold power {n}: smeared vs forward, m/M = .1,.01,.001,.0001:", " | ".join(out))
