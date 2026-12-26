"""Shared numbers and the background calculation. Units: c = 1 unless stated."""
import numpy as np

C = 299792458.0            # m/s
GN = 6.67430e-11           # m^3 kg^-1 s^-2
MPC = 3.0856775814913673e22
YR = 3.15576e7
KM = 1000.0

H = 0.674                  # reference cosmology for the energy budget (Planck-like)
H0 = H * 100 * KM / MPC    # 1/s
OM = 0.315
OGAM = 2.473e-5 / H**2     # photons, T = 2.7255 K
ONU1 = OGAM * (7 / 8) * (4 / 11) ** (4 / 3)   # one neutrino species
OR = OGAM + 3.046 * ONU1
OL = 1 - OM - OR
RHOC = 3 * H0**2 / (8 * np.pi * GN)           # kg/m^3
RH = C / H0                # Hubble length in metres

# lower limit on the noise, 2511.10738 and 2605.05375, for the scalar channel
D_FLOOR_QUOTED = 1e-71


def E(a, om=OM, orad=OR, ol=OL):
    return np.sqrt(om / a**3 + orad / a**4 + ol)


def grid(a0=1e-14, n=20001):
    N = np.linspace(np.log(a0), 0, n)
    return N, np.exp(N)


def cumtrap(y, x):
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def q_of(D, ell):
    """Energy input per Hubble time over the critical density today.
    Q = D Lambda^3 / (48 pi^3 G), D = 1/alpha, Lambda = 1/ell (a wavenumber)."""
    return D * (RH / ell) ** 3 / (18 * np.pi**2)


def history(cutoff="physical"):
    """rho_GW(a) / (rho_c0 * q): solves d(rho a^4)/dt = Q a^4 for a cut-off at
    fixed physical length, or Q a^-3 a^4 for a cut-off fixed in comoving length."""
    N, a = grid()
    src = a**4 if cutoff == "physical" else a
    I = cumtrap(src / E(a), N)
    # start of the grid: deep in radiation era, t = a^2/(2 sqrt(OR)) and power law
    p = 6 if cutoff == "physical" else 3
    I += a[0] ** p / (p * np.sqrt(OR))
    return a, I / a**4


def time_of(a):
    N = np.linspace(np.log(1e-16), np.log(a), 40001)
    x = np.exp(N)
    return (np.trapezoid(1 / E(x), N) + 1e-32 / (2 * np.sqrt(OR))) / H0
