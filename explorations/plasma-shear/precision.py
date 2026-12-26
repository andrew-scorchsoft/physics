"""How good would the data have to be? Invent a plasma that does follow the gravity pattern,
rho/w = max(s/4 pi, rho_LO/w), and ask how low the no-peak cap could get.
The assumed floor is `a` times its true background above w = 2.146 pi T or 10 T."""
import numpy as np
from scipy.integrate import quad
from cap import K, rho_lo, g_norm, lp
s = 5.0
eta = s / (4 * np.pi)
G = lambda t: sum(quad(lambda w: K(t, w) / np.pi * max(eta * w, rho_lo(w)), a, b, limit=300)[0]
                  for a, b in ((1e-9, 5), (5, 40), (40, 400)))
taus = [k / 36 for k in range(8, 19)]
print("made-up plasma with eta/s = 0.0796. Cap on eta/s:")
print("G/G_norm at the midpoint", round(G(.5) / g_norm(.5), 3))
for err in (.02, .005, .001, .0001):
    d = [(t, G(t) / g_norm(t), err * G(t) / g_norm(t)) for t in taus]
    print(f"error {err:.2%}:", {(a, round(L, 2)): round(lp(d, 2, a, L) / s, 3)
          for a in (.9, .95, .98) for L in (10, 2.146 * np.pi)})
