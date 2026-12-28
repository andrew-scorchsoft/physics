"""Compares the paper's two formulas for rho_s(u) with masses from referee-1-spectrum.py at 48 points (the numerators have 32 coefficients).
Usage: python3 referee-1-rho.py PATH_TO/referee-1-flag8.py   (only its stored coefficients are read)"""
import ast, re, sys, itertools as it
from fractions import Fraction as Fr
import numpy as np
import importlib.util, os
_s = importlib.util.spec_from_file_location("spec", os.path.join(os.path.dirname(os.path.abspath(__file__)), "referee-1-spectrum.py"))
_m = importlib.util.module_from_spec(_s); _s.loader.exec_module(_m); globals().update({k: v for k, v in vars(_m).items() if not k.startswith("_")})
NUM = ast.literal_eval(re.search(r"^NUM=(\{.*?\})\s*$", open(sys.argv[1]).read(), re.S | re.M).group(1))
def rho(key, u):
    co, dd = NUM[key]; u = Fr(u); n = Fr(0)
    for c in co: n = n*u + c
    return float(n/dd/((u-48)**7*(u*u-16*u+928)**12))
us = list(np.linspace(8, 36-4*31**.5, 24)[:-1]) + list(np.geomspace(58.28, 3000, 25)); bad = []
for u in us:
    x = spectrum(shape(u), fluxes(shape(u))[0], "8"); r = [rho("4", u), rho("4.45", u)]
    err = min(max(abs(np.prod(np.delete(k + x/4, t))/r[i] - 1) for i, k in enumerate((1, 89/80))) for t in it.combinations(range(15), 3))
    bad.append(err); assert r[0] < 0 and r[1] < 0 and x[0] < -4.45
print("%d points: worst relative error when 12 of the 15 masses are matched to both formulas at once: %.1e" % (len(us), max(bad)))
