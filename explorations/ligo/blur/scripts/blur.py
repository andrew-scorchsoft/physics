"""Blurred gravity with noise: least noise the experiments allow, and the wave energy that noise makes.

Two functions of wavenumber k define a version of the theory (see README, "Versions"):
  R(k)  what is left of Newton's pull between two point masses, 1 at small k
  N(k)  the noise in the metric that matter and light feel, over the local theory's noise D = 1/alpha
Complete positivity ties decoherence to both, at each k. Written over the local theory's rate it's at least R^2/N.
So for a body whose density has Fourier transform m(k):
  loss or force noise  =  (1/D) * integral of weight(k) * R(k)^2/N(k) dk
  wave energy          =  D * integral of k^2 N(k) dk        (q: energy made per Hubble time over the critical density)
Cauchy-Schwarz then bounds the energy from below for ANY noise function N(k): see least_q().

The action's constants (K, alpha >= 3 beta) come from ../../classical/scripts/interference.py. SI units."""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../classical/scripts"))
import numpy as np
from scipy.special import spherical_jn
import interference as si
import bound
from cosmo import RH, H0, RHOC, C, GN

hbar, u, KA = si.hbar, si.u, 2/3*si.K            # KA: decoherence per (kg/m^3)^2, times alpha - beta >= (2/3) alpha
QA, QB = 1.28, 3.58                              # most q the expansion allows (classical/scripts/fit.py, claim 3)
D_LIGO = bound.ceiling(7.5e-10)                  # 2.4e-67
k = np.geomspace(1e-1, 1e17, 72001)              # 1/m: from 10 m to well inside a nucleus
integ = lambda y: np.trapezoid(y*k, np.log(k))

# ---- blur shapes: R(k) for a length l ----
SHAPES = {
    "gauss":   lambda x: np.exp(-x*x),           # each body blurred by a Gaussian of standard deviation l
    "yukawa":  lambda x: 1/(1 + x*x),            # Newton minus a Yukawa force of range l
    "yukawa2": lambda x: 1/(1 + x*x)**2,         # each body blurred by exp(-r/l)
    "sharp":   lambda x: (x < 1)*1.,             # nothing below wavelength 2 pi l
}

# ---- weights: every experiment is a sum over k ----
def nuclei(mass_number_kg, rms):                 # Gaussian nucleus, form factor squared
    return np.exp(-(k*rms)**2/3)

def w_sodium(grain=True):
    """Loss exponent of the fringe, times D (uniform ball, plus separate nuclei if grain)."""
    m2 = np.where(k*si.R < 1e-3, 1, 3*spherical_jn(1, np.minimum(k*si.R, 1e8))/(k*si.R))**2*si.M**2
    if grain: m2 = m2 + si.N*si.MN**2*nuclei(si.MN, 2.99e-15)*(1 - np.exp(-(k*2e-10)**2))
    x = np.maximum(k*si.SMAX, 1e-12); F = np.where(x < 1e-3, x*x/18, si.f(np.maximum(x, 1e-3)))
    return 2*KA*si.T*k**2*m2*F/(2*np.pi**2)

LPF_M, LPF_L, LPF_S = 1.928, 0.046, (1.74e-15)**2     # kg, m, (m/s^2)^2/Hz one-sided, between the two cubes. As quoted in 2611.38148 and 2605.05375
def w_lpf(grain=True):
    """One-sided differential acceleration noise of LISA Pathfinder's two cubes, times D.
    Force noise on one cube is 4 hbar^2 KA/D * integral (dm/dx)^2, m the density. The faces give a flat weight in k.
    Flat holds for k L >> 1. Below k = 3/L we count nothing, which only weakens the bound."""
    rho = LPF_M/LPF_L**3; w = 2*rho**2*LPF_L**2/np.pi*(k > 3/LPF_L)
    if grain:                                     # gold and platinum nuclei, mass 196.1 u, one per 15 cubic angstroms
        mA = 196.1*u; w = w + LPF_M*mA*k**4/3/(2*np.pi**2)*nuclei(mA, 5.4e-15)*(1 - np.exp(-(k*2.5e-10)**2))
    return 2*4*hbar**2*KA*w/LPF_M**2

def w_heat():
    """Heating per kg of matter, times D. For CSL noise this is (3/4) hbar^2 lambda/(m0 r)^2."""
    return hbar**2*KA*k**4/(2*np.pi**2)*nuclei(1, 3e-15)

HEAT = 1e-11                                     # W/kg, unexplained heat in cold experiments (1801.06857)
XRAY = 0.75*hbar**2/u**2*3.7e-3                  # W/kg equivalent of XENONnT's lambda/r^2 < 3.7e-3 (2506.05507)
EPS = bound.allowed(si.M, si.V)                  # 0.34: the most loss the sodium fringes allow
TESTS = {"sodium": (w_sodium, EPS), "pathfinder": (w_lpf, LPF_S), "heat": (w_heat, HEAT), "xray": (w_heat, XRAY)}
_W = {}
def weight(name, grain=True):
    key = (name, grain)
    if key not in _W: _W[key] = TESTS[name][0]() if "heat" in name or "xray" in name else TESTS[name][0](grain)
    return _W[key]

# ---- a given version ----
def least_D(name, R, N, grain=True):
    with np.errstate(divide="ignore", invalid="ignore"): S = np.where(R == 0, 0, R*R/N)
    return integ(weight(name, grain)*S)/TESTS[name][1]

def q_of(D, N): return D*RH**3/(18*np.pi**2)*3*integ(k*k*N)

# ---- any N(k) at all ----
def least_q(name, R, grain=True):
    """Least q over every noise function N(k) >= 0: (integral of k R sqrt(weight))^2, by Cauchy-Schwarz."""
    return RH**3/(6*np.pi**2)/TESTS[name][1]*integ(k*R*np.sqrt(weight(name, grain)))**2

def best_N(name, R, grain=True): return R*np.sqrt(weight(name, grain))/k

if __name__ == "__main__":
    one = np.ones_like(k)
    print("check: local theory, smooth ball: least D over LIGO's most (mean cluster) %.0f; published bound.py ball %.0f" %
          (least_D("sodium", one*(k < 1e11), one, False)/D_LIGO, si.floor(si.ball(R=bound.radius(si.M)), EPS)/D_LIGO))
    for sh in SHAPES:
        print("\n", sh, "\n l (um) | least D: sodium, pathfinder, heat, xray | q with N = R: same order | q for the best N(k): same order")
        for l in (.015, .05, .1, .3, 1, 3, 10, 20, 30, 40, 100, 300, 1000):
            R = SHAPES[sh](k*l*1e-6); D = [least_D(t, R, R) for t in TESTS]
            print("%7.3g |" % l, " ".join("%8.1e" % x for x in D), "|", " ".join("%8.1e" % q_of(x, R) for x in D), "|",
                  " ".join("%8.1e" % least_q(t, R) for t in TESTS), "| smooth", " ".join("%8.1e" % least_q(t, R, False) for t in ("sodium", "pathfinder")))
