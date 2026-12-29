"""Retrospective D249 scale comparisons from FREEZE.md. Python standard library."""
from math import exp, expm1, fsum, inf, isclose, pi, sqrt

# IAU 2015 B3, CODATA 2022. SI, with a Julian year, au and the IAU parsec.
GM_SUN = 1.3271244e20
L_SUN = 3.828e26
C = 299792458
G = 6.67430e-11
GYR = 1e9 * 365.25 * 86400
KPC = 1000 * 648000 * 149597870700 / pi
SOLAR_UNIT = L_SUN * GYR / ((GM_SUN / G) * C**2)

# Bahcall, Pinsonneault & Basu, astro-ph/0010346, section 3.1, Table 2.
# Main-sequence ages 0:0.2:4.4 Gyr, then the calibration at 4.57 Gyr.
AGES = [i / 5 for i in range(23)] + [4.57]
POWER = [.677, .721, .733, .744, .754, .764, .775, .786, .797, .808,
         .820, .831, .844, .856, .869, .882, .896, .910, .924, .939,
         .954, .970, .986, 1.]
# Mistele et al., 2406.09685 Tables 1 (edges) and 2 (All, R < 300 kpc).
EDGES = [9., 10.5, 10.8, 11.1, 11.5]
MEASURED = [(137.3, 11.5), (182.1, 10.8), (204.7, 8.2), (260.2, 6.2)]


def history(tau):
    """Units L_sun Gyr. Linear interpolation, monotone envelope, direct quadrature."""
    assert len(AGES) == len(POWER)
    lower = nominal = upper = 0.
    simpson = []
    for a, b, p, q in zip(AGES, AGES[1:], POWER, POWER[1:]):
        h = b - a
        assert h > 0 and q >= p
        decay = exp(-h / tau)
        width = h if tau == inf else -tau * expm1(-h / tau)
        ramp = h / 2 if tau == inf else tau * (h - width) / h
        lower = decay * lower + (p - .0005) * width
        nominal = decay * nominal + p * width + (q - p) * ramp
        upper = decay * upper + (q + .0005) * width
        n = 128
        for i in range(n + 1):
            u = i / n
            weight = 1 if i in (0, n) else 4 if i % 2 else 2
            simpson.append(h * weight / (3 * n) * ((1-u)*p + u*q)
                           * exp((a + h * u - AGES[-1]) / tau))
    assert isclose(nominal, fsum(simpson), rel_tol=1e-11)
    assert 0 < lower <= nominal <= upper
    return lower, nominal, upper


def solar():
    print('Present solar rest energy [J]', (GM_SUN / G) * C**2)
    for tau in (inf, 1.):
        bracket = history(tau)
        print(f'tau={tau} Gyr, effective luminosity integral [L_sun Gyr]', bracket)
        print('For an equal solar mass in retained energy the net power factor would be',
              1 / (bracket[1] * SOLAR_UNIT))
        for frac in (.01, .25):
            print(f'  net power cap {frac:.0%}, present watts {frac * L_SUN:.4g}, '
                  f'retained joules {frac * bracket[1] * L_SUN * GYR:.6g}')
            print('  retained mass / present M_sun, monotone low, linear, monotone high:',
                  *(f'{frac * i * SOLAR_UNIT:.7g}' for i in bracket))


def galaxies():
    radius = 50 * KPC
    depletion = .01
    assert len(MEASURED) + 1 == len(EDGES)
    for edge, (speed, err) in zip(EDGES[1:], MEASURED):
        print(f'log10 upper {edge}, target central/lower [km/s] {speed:.1f} {speed-2*err:.1f}')
        for shift in (0., .2):
            baryons = 10**(edge + shift)
            initial = baryons / (1 - depletion)
            retained = initial * depletion
            limit = sqrt(GM_SUN * initial / radius) / 1000
            bend = 4 * GM_SUN * retained / (radius * C**2)
            assert isclose(baryons + retained, initial)
            assert isclose(bend, 4 * depletion * (1000 * limit / C)**2)
            print(f'  shift {shift:+.1f}, ceiling {limit:.4f} km/s, '
                  f'field mass <= {retained:.6g} M_sun, added bend <= {bend:.6g} rad')
            for target in (speed, speed - 2 * err):
                need = radius * (1000 * target)**2 / GM_SUN
                f = max(0., 1 - baryons / need)
                ratio = max(0., need / baryons - 1)
                assert isclose(f / (1-f), ratio)
                print(f'    target/ceiling {target/limit:.4f}, required depletion >= {100*f:.4f}%, '
                      f'required field/baryons >= {ratio:.5g}')


if __name__ == '__main__':
    solar()
    galaxies()
