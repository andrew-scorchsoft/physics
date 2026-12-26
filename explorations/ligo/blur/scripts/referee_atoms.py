"""Part 3. Unblurred theory: is there a bound as general as the draft's Theorem 1 but stronger?
Take one free atom whose mass stays within a distance a of its centre, arranged in any way.
d<P_x^2>/dt = 2 hbar^2 K (alpha-beta) <int (dm/dx)^2>  >=  2 hbar^2 K (alpha-beta) * 15 m^2/(4 pi a^5).
Proof of the last step: on each line along x the density vanishes at the ends of the chord, so with
f = (l^2-x^2)/2 (l = half-chord), m^2 = (int m)^2 = (int f' dm/dx)^2 <= int f'^2 * int (dm/dx)^2,
and int f'^2 d3x = 4 pi a^5/15."""
import numpy as np, sympy as sp
from referee_numbers import K, A, hb, kB, u, G, c, pi, DLIGO
r, a_, x = sp.symbols("r a x", positive=True)
l = sp.sqrt(a_**2-r**2)
print("int f'^2 over the ball =", sp.simplify(sp.integrate(2*sp.pi*r*sp.Rational(2, 3)*l**3, (r, 0, a_))))

heat = lambda I, m: 2*hb**2*K*A*I/(m*kB)              # K per second, T = m<v_x^2>/kB
LIM = 80e-12                                          # 87Rb: 20 +- 30 pK/s (1407.6995), plus two sigma
m = 87*u
print("\nRb-87 cloud, LIGO's largest noise. Heating limit %.0e K/s" % LIM)
for a in (2.5e-10, 3e-10, 5e-10, 1e-9):
    h = heat(15*m**2/(4*pi*a**5), m); print("  mass anywhere within %.1e m: %.2e K/s, short by %.1e" % (a, h, h/LIM))
s = 4.2e-15/np.sqrt(3); h = heat(m*m/(2*s*s*(4*pi)**1.5*s**3), m)
print("  mass in the nucleus (rms 4.2 fm): %.1e K/s, short by 10^%.1f" % (h, np.log10(h/LIM)))
lmin = (2*hb**2*K*A*m/(2*(4*pi)**1.5*kB*LIM))**.2
print("  Gaussian loss blur exp(-k^2 l^2) needed: l > %.1f nm" % (lmin*1e9))

print("\nThe draft's own Theorem 1 (2 K (alpha-beta) M^2/V t) for one caesium atom held 70 s, 1.9 um apart,")
print("contrast 0.03 (figures as quoted in 2611.38148), all loss allowed, ln(1/0.03)=3.5:")
m = 133*u
for a in (3e-10, 3.5e-10):
    e = 2*K*A*m*m/(4/3*pi*a**3)*70; print("  a=%.1e: exponent %.0f, short by %.0f" % (a, e, e/3.5))

print("\nBulk heating, power per kg = hbar^2 K A int|grad m|^2 / m_nucleus per nucleus")
mc = 64*u; s = 3.9e-15/np.sqrt(3)
P = hb**2*K*A*3*mc**2/(2*s*s*(4*pi)**1.5*s**3)/mc/mc
print("  copper, mass in nuclei: %.1e W/kg" % P)
a = 1.41e-10
print("  copper, atom's mass anywhere in its own ball but vanishing at its edge (a = %.2e): %.1e W/kg" % (a, hb**2*K*A*45/(4*pi*a**5)))
print("  copper, uniform jelly: nothing from the bulk, so there is no bound without assuming atoms are lumpy")

print("\nWITHOUT LIGO AND WITHOUT WAVES: still-field noise alone.")
print("2605.05375: D_scalar*(alpha-beta)/2 >= 25/18 for every beta, and Pathfinder's metric noise gives D_scalar <= 1.0e-55.")
from referee_numbers import M, SLIM, S
I = M*196.1*u/(2*(5.4e-15/np.sqrt(3))**5*(4*pi)**1.5)
for name, amax in (("Rb cloud, mass anywhere within 3.0 A", A*LIM/heat(15*(87*u)**2/(4*pi*3e-10**5), 87*u)),
                   ("Rb cloud, mass anywhere within 2.5 A", A*LIM/heat(15*(87*u)**2/(4*pi*2.5e-10**5), 87*u)),
                   ("Rb cloud, mass in the nucleus", A*LIM/h),
                   ("Pathfinder's own recoil, mass in nuclei", A*SLIM/S(I))):
    d = 25/9/amax; print("  %-42s alpha-beta <= %.1e, so D_scalar >= %.1e: over Pathfinder's ceiling by %.1e" % (name, amax, d, d/1.0e-55))

print("\nEXPANSION if only the waves' pressure counts (closure B): p' = -4Hp + Q/3, H' = -1.5H^2 - 4 pi G p + 1.5 OL (H0 = 1)")
from scipy.integrate import solve_ivp
for q in (3.58, 4.3e4, 2.7e16):                       # q = Q/(H0 rho_crit)
    f = lambda t, y: [-4*y[1]*y[0]+q/3, -1.5*y[1]**2-1.5*y[0]+1.5*.69]      # y0 = p/rho_crit, y1 = H
    stop = lambda t, y: y[1]; stop.terminal = True; stop.direction = -1
    r = solve_ivp(f, (0, 5), [0, 1.], events=stop, rtol=1e-8, atol=1e-12, max_step=.05)
    print("  q=%.1e: expansion, started from today's rate, %s" % (q, "stops after %.1e Hubble times" % r.t_events[0][0] if len(r.t_events[0]) else "does not stop within 5"))
