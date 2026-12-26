"""How good would the data have to be? Invent a plasma that follows the gravity pattern,
rho/w = max(s/4 pi, rho_LO/w), and ask how low the no-peak cap could get.
"floor" assumes the background is at least 98% of the truth above Lam. "both sides" also caps it at 102%."""
import numpy as np
from scipy.integrate import quad
from cap import K, rho_lo, g_norm, lp
s = 5.0
eta = s / (4 * np.pi)
G = lambda t: sum(quad(lambda w: K(t, w) / np.pi * max(eta * w, rho_lo(w)), a, b, limit=300)[0]
                  for a, b in ((1e-9, 3), (3, 5), (5, 40), (40, 400)))
taus = [k / 36 for k in range(8, 19)]
g = [G(t) / g_norm(t) for t in taus]
# Above w = 3 the background exceeds eta w here, so the truth there is rho_LO.
assert rho_lo(3.0) > eta * 3 * 0.98, (rho_lo(3.0), eta * 3)
print("made-up plasma with eta/s = 0.0796. Cap on eta/s:")
for err in (.02, .01, .001, .0001):
    d = [(t, x, err * x) for t, x in zip(taus, g)]
    out = []
    for L in (10, 2.146 * np.pi, 5):
        for c in (None, 1.02):
            v = lp(d, 2, .98, L, ceil=c)
            out.append(f"above {L:.1f}T {'both sides' if c else 'floor'}: " + ("none" if v is None else f"{v/s:.3f}"))
    print(f"error {err:.2%}  " + "; ".join(out))
