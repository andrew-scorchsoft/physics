"""T12-42. Does the second law limit the number of species in black hole evaporation?

N species each carry the same emission. Energy flux and entropy flux are both proportional to N,
so the ratio (entropy out)/(horizon entropy lost) cannot depend on N. Checked for bosons with a
simple absorption model (geometric, plus a low-frequency cut), T = 1.
"""
import numpy as np
from scipy.integrate import quad
def ratio(N, cut):
    G = lambda w: N*w**2/(1 + (cut/w)**4)          # modes times greybody weight
    gam = lambda w: 1/(1 + (cut/w)**4)
    def s(w):
        n = gam(w)/np.expm1(w); return N*w**2*((n+1)*np.log1p(n) - n*np.log(n))
    E = quad(lambda w: G(w)*w/np.expm1(w), 1e-6, 60, limit=400)[0]
    S = quad(s, 1e-6, 60, limit=400)[0]
    return S/E                                       # horizon entropy lost = E/T = E
for cut in (1e-3, 1.0, 3.0):
    print(f"greybody cut {cut}:", [round(ratio(N, cut), 4) for N in (1, 100, 1e6, 1e32)])
