"""A family of matched backgrounds approaching the standard clustering limit."""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
OB, OC, OR = .049, .265/.999, .000092
OL = 1 - OB - OC - OR
A = 64 * np.sqrt(1/.999 - 1)


def fields(n):
    matter = 3 * OC * np.exp(-3*n)
    e2 = OR*np.exp(-4*n) + (OB+OC)*np.exp(-3*n) + OL
    return matter, np.sqrt(e2)


def primitive(s):
    return .5 * (s*np.sqrt(1+s*s) + np.arcsinh(s))


def diagnostic(radius, z):
    n = -np.log1p(z)
    eps = 1 / radius
    s0 = A * eps
    b = radius / (1 + s0*s0)
    path, _ = quad(lambda t: np.sqrt(fields(t)[0])/fields(t)[1], n, 0, epsabs=1e-12)
    target = primitive(s0) + path/(2*b)
    s = brentq(lambda y: primitive(y)-target, 0, 3, xtol=1e-14)
    y_leading = A + path/2
    x = b * (1+s*s)
    deficit = s*s/(1+s*s)
    shape = 1/(1+s*s)
    drift = np.sqrt(fields(n)[0])/fields(n)[1]*s/(np.sqrt(1+s*s)*x)
    # Integrating directly provides a cross-check independent of the implicit inversion.
    def rhs(t, y):
        rho, h = fields(t)
        return -np.sqrt(rho)/(2*b*h*np.sqrt(1+y*y))
    numeric = solve_ivp(rhs, (0,n), [s0], rtol=1e-11, atol=1e-13, method='DOP853').y[0,-1]
    assert abs(s-numeric) < 5e-11
    return dict(radius=radius, f0=1/(1+s0*s0), redshift=z,
                true_dust_fraction=shape, missing_dust_fraction=deficit, alpha=2/x**2,
                dlnm_dN=drift, scaled_missing=deficit/eps**2,
                leading_scaled_missing=y_leading**2,
                scaled_force=(2/x**2)/eps**2)


if __name__ == '__main__':
    rows = [diagnostic(r,z) for r in [64,128,256,512,1024] for z in [0,3,100,1089,10000,1e6]]
    with (OUT/'closure.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    for row in rows:
        if row['redshift']==1089:print(row['radius'],row['missing_dust_fraction'], row['scaled_missing'],row['leading_scaled_missing'])
