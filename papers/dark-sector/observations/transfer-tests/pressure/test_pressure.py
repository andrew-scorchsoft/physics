"""Two counter-propagating modes of a free real scalar, in units hbar=c=1."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.constants import electron_volt, h, hbar, c, parsec
from scipy.sparse import diags, eye, kron

DENSITY_EV_M3 = 0.4 * 1e9 * 1e6
SPEED_OVER_C = 1e-3


def check_field_moments():
    """Evaluate the canonical stress directly, with one spatial period and two modes."""
    cutoff = 14
    lower = diags(np.sqrt(np.arange(1, cutoff)), 1, format="csr")
    identity = eye(cutoff, format="csr")
    a, b = kron(lower, identity), kron(identity, lower)
    vacuum = np.zeros(cutoff**2)
    vacuum[0] = 1
    pair = vacuum.astype(complex) * np.sqrt(0.8)
    pair[cutoff+1] = np.sqrt(0.2) * np.exp(0.41j)
    phase = 0.32
    coherent = np.ones(cutoff, dtype=complex)
    for i in range(1, cutoff):
        coherent[i] = coherent[i-1] * (0.53 * np.exp(1j * phase)) / np.sqrt(i)
    coherent /= np.linalg.norm(coherent)
    product = np.kron(coherent, coherent)
    one_each = np.zeros_like(vacuum)
    one_each[cutoff+1] = 1
    dephased = [(vacuum, 0.8), (one_each, 0.2)]
    for k in (0.001, 0.7):
        # Choose a box of volume one for the operator check. Use a periodic x length
        # 2*pi/k and transverse area k/(2*pi) so the mode normalization agrees.
        mass = 1.
        omega = np.hypot(mass, k)
        eta = (mass**2 + 2*k**2/3) / omega**2
        for label, ensemble in [('coherent', [(product, 1.)]), ('pair', [(pair, 1.)]),
                                ('dephased', dephased)]:
            def expected(op):
                return sum(prob*np.vdot(s, op@s) for s, prob in ensemble)
            n_total = expected(a.getH()@a + b.getH()@b).real
            anomalous = expected(a@b)
            for t in (0., 0.49/omega, 1.23/omega):
                total = np.zeros(2)
                for xphase in 2*np.pi*np.arange(8)/8:
                    forward = np.exp(1j*(xphase-omega*t))*a / np.sqrt(2*omega)
                    backward = np.exp(1j*(-xphase-omega*t))*b / np.sqrt(2*omega)
                    ops = (forward+backward, -1j*omega*(forward+backward),
                           1j*k*(forward-backward))
                    squares = []
                    for op in ops:
                        field = op+op.getH()
                        normal = sum(prob*np.linalg.norm(field@s)**2 for s, prob in ensemble)
                        squares.append(normal - np.linalg.norm(field@vacuum)**2)
                    amplitude, kinetic, gradient = squares
                    total += [0.5*(kinetic+gradient+mass**2*amplitude),
                              0.5*(kinetic-mass**2*amplitude)-gradient/6]
                expected_p = k*k*n_total/(3*omega)-2*omega*eta*np.real(anomalous*np.exp(-2j*omega*t))
                np.testing.assert_allclose(total/8,[omega*n_total,expected_p],atol=2e-12)
            ratio = 2*abs(anomalous)/n_total
            np.testing.assert_allclose(ratio, {'coherent':1.,'pair':2.,'dephased':0.}[label],atol=2e-12)
            print(f'k/m={k:g}, {label}: ratio to separable ceiling = {ratio:.8f}')


def write_sensitivity(timing, output):
    # The reference table uses the nonrelativistic rest-mass frequency. In this
    # dimensional estimate neglect O(v²) differences in the timing transfer.
    rows = []
    for point in csv.DictReader(timing.open()):
        mass_ev = float(point['mass_eV'])
        energy = mass_ev / np.sqrt(1-SPEED_OVER_C**2)
        size = 2*np.pi*hbar*c/(energy*electron_volt*SPEED_OVER_C)
        n = DENSITY_EV_M3*size**3/(2*energy)
        # Rationalised square root retains the tiny positive difference.
        frac = (1/n)/(np.sqrt(1+1/n)+1)
        rows.append((mass_ev,2*energy*electron_volt/h,size/parsec,n,frac,
                     frac*float(point['two_endpoint_white_snr_upper'])))
    with output.open('w') as file:
        writer=csv.writer(file)
        writer.writerow(['mass_eV','pressure_hz','box_length_pc','mean_occupation_per_mode',
                         'max_fraction_above_separable','optimistic_excess_snr_envelope'])
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--timing', type=Path,
                        default=Path(__file__).resolve().parents[2]/'survey/timing/timing_results.csv')
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('sensitivity.csv'))
    args=parser.parse_args()
    check_field_moments()
    write_sensitivity(args.timing, args.output)
