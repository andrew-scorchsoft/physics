"""The sizes at which gravity starts to matter, from ordinary physics with no new force."""
import numpy as np
h, G, c, mn, mp, me, e2 = 1.054572e-34, 6.6743e-11, 2.99792e8, 1.674927e-27, 1.672622e-27, 9.10938e-31, 2.307078e-28
ly, pc = 9.4607e15, 3.0857e16
print("1. Two neutrons held together by gravity alone: lowest level, like an atom")
a = 2 * h**2 / (G * mn**3)
print(f"   size = {a:.2e} m = {a/ly/1e6:.1f} million light years; binding energy {G*mn**2/(2*a)/1.602e-19:.1e} eV")
print("2. Lump whose own gravity matches its quantum spreading: R = hbar^2/(G M^3)")
for n, rho in (("water", 1000), ("gold", 19300)):
    R = (h**2 / (G * (4*np.pi/3*rho)**3))**0.1; M = 4*np.pi/3*rho*R**3
    print(f"   {n}: radius {R*1e6:.3f} micrometres, mass {M:.1e} kg, {M/mn:.1e} nucleons")
print("3. Body whose gravity rivals its chemical bonds (5 eV per 20 nucleons, density 3000)")
E = 5*1.602e-19/(20*mn); R = np.sqrt(5*E/(4*np.pi*G*3000)); print(f"   radius about {R/1e3:.0f} km for the whole binding energy")
sig = 1e8; print(f"   radius about {np.sqrt(3*sig/(2*np.pi*G))/3000/1e3:.0f} km where central pressure passes 100 MPa, roughly rock strength")
print("4. Neutron above a floor on Earth: lowest level"); z = 2.33811*(h**2/(2*mn**2*9.80665))**(1/3)
# cross-check by solving the Schrodinger equation directly
N = 4000; L = 100e-6; x = np.linspace(L/N, L, N); d = x[1]-x[0]
from scipy.linalg import eigh_tridiagonal
w = eigh_tridiagonal(h**2/(mn*d*d)+mn*9.80665*x, np.full(N-1, -h**2/(2*mn*d*d)), select='i', select_range=(0, 1))[0]
print(f"   {z*1e6:.2f} micrometres (Airy), {w[0]/(mn*9.80665)*1e6:.2f} (direct); next level {w[1]/(mn*9.80665)*1e6:.2f}")
print("5. Length matching dark energy, (hbar c/rho)^(1/4)")
rho = 0.685*3*(67.4e3/(1e6*pc))**2/(8*np.pi*G)*c**2; print(f"   {(h*c/rho)**0.25*1e6:.0f} micrometres")
print("6. Gravity over electric force"); print(f"   two protons {G*mp**2/e2:.1e}; ratio reaches 1 at mass {np.sqrt(e2/G):.2e} kg")
print("7. Share of Earth's self-gravity from pairs closer than 40 micrometres")
print(f"   about {1.25*(40e-6/6.371e6)**2:.0e} (uniform ball)")
