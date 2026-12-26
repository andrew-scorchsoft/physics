"""Continuum spectral checks of two finite-interval minima. Run python spectrum.py.

A=1, Z=1, centre time zero. Use a real spatial harmonic of unit mean square.
Neumann (N) has T_tt=k² f and Dirichlet (D) has rephased T_ty=k g, with
f the boundary value and g the inward derivative. The respective transforms
on z>=0 are integral dz times cos(qz) and sin(qz), with inverse factor 2/pi.

For record 1 the minimising displacement is cosh(kz) or sinh(kz)/k inside,
continued from z=1 by a decaying exponential. Initial velocity vanishes.
Acting with -d_z²+k² gives a delta function at the corner of strength k exp(k)
or exp(k), respectively. Hence the transforms U have numerators k exp(k) cos q
and exp(k) sin q over q²+k². For record t the displacement vanishes. The
initial velocity is the same interior profile cut off at 1, with transform V.
Its jump is allowed in L². Neither minimiser has a frequency cutoff.

In the convention stress=2 Re integral p(omega) exp(-i omega t) d omega,
p_N = k² (omega U+i V)/(pi q), p_D = k (omega U+i V)/pi.
We integrate omega |p|²/rho and reconstruct the real stress independently
of the analytic spatial energy integrals. The integrable threshold of the
Neumann spectral density is resolved by q=sqrt(omega²-k²).
"""
import csv
from math import cosh, exp, pi, sinh
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


TIMES = np.array([0., .25, .625, .875])


def transform_parts(q, k, neumann, linear):
    """U (constant) or V (linear) is (a cos q + b sin q)/(q²+k²)."""
    if linear:
        if neumann:
            return k*sinh(k), q*cosh(k)
        return -q*sinh(k)/k, cosh(k)
    if neumann:
        return k*exp(k), 0.
    return 0., exp(k)


def rule(length, panels, order):
    x, w = leggauss(order)
    step = length/panels
    return ((np.arange(panels)[:, None]+(x+1)/2)*step).ravel(), np.tile(w*step/2, panels)


def integrate(k, neumann, linear, split, order):
    # Real q in (0,split). Evaluate the two stress spectra, including d omega/dq.
    q, w = rule(split, 2*split, order)
    omega = np.sqrt(q*q+k*k)
    a, b = transform_parts(q, k, neumann, linear)
    transform = (a*np.cos(q)+b*np.sin(q))/omega**2
    scale = k*k if neumann else k
    rho = k**4/(pi*q) if neumann else k*k*q/pi
    p = scale*(1j if linear else omega)*transform/(pi*(q if neumann else 1.))
    jac = q/omega
    partial = w @ (jac*omega*abs(p)**2/rho)
    record = (2/scale)*np.real(np.exp(-1j*np.outer(TIMES, omega)) @ (w*jac*p))

    # Energy tail. Expand the squared transform into a nonoscillating
    # rational term and the real part of a term proportional to exp(2iq).
    # Map the former to a finite interval using q=split/x.
    x, w = rule(1., 2, order)
    q = split/x
    a, b = transform_parts(q, k, neumann, linear)
    power = 2 if linear else 1
    smooth = w @ ((a*a+b*b)*split/(2*pi*x*x*(q*q+k*k)**power))

    # For the oscillatory tails rotate q=split+i y in the right half-plane.
    # No pole or branch cut is crossed. In particular g=1 has only a
    # conditionally convergent reconstruction on the real axis.
    # Im sqrt(q²+k²) <= y, so each time phase decays at least as exp(-y/8).
    # Beyond y=512, |a-i b| <= 10 exp(8) |q| and |q²+k²| >= .99 |q|²
    # bound the omitted record tail by 2e5 exp(-64) < 4e-23.
    y, w = rule(512., 256, order)
    q = split+1j*y
    omega = np.sqrt(q*q+k*k)
    a, b = transform_parts(q, k, neumann, linear)
    coeff = a-1j*b
    oscillatory = np.real(w @ (1j*coeff**2*np.exp(2j*q)/(2*pi*(q*q+k*k)**power)))
    angles = np.outer(TIMES, omega)
    pos, neg = np.exp(1j*(q+angles)), np.exp(1j*(q-angles))
    time_factor = (pos-neg)/(1j*omega) if linear else pos+neg
    kernel = coeff*(1. if neumann else q)/(pi*(q*q+k*k))
    record += np.real(time_factor @ (1j*w*kernel))
    return partial+smooth+oscillatory, record, partial, smooth, oscillatory


def check(k, neumann, linear):
    # Spatial integral including the minimal end term. The velocity-only
    # case has no end term. All energies use the canonical factor 1/2.
    if linear:
        inside = (sinh(2*k)/(8*k)+.25) if neumann else (sinh(2*k)/(8*k)-.25)/k**2
        end = 0.
    else:
        inside = (k if neumann else 1/k)*sinh(2*k)/4
        end = k*(cosh(k) if neumann else sinh(k)/k)**2/2
        closed = k*(exp(2*k)+1)/4 if neumann else (exp(2*k)-1)/(4*k)
        assert abs((inside+end)/closed-1) < 2e-14
    exact = inside+end
    value, record, partial, smooth, osc = integrate(k, neumann, linear, 37, 24)
    other, record2, *_ = integrate(k, neumann, linear, 61, 32)
    target = TIMES if linear else np.ones_like(TIMES)
    err = abs(value-exact)
    record_err = max(abs(record-target))
    repeat = abs(value-other)/exact
    repeat_record = max(abs(record2-record))
    assert max(err/exact, repeat) < 5e-12
    assert max(record_err, repeat_record) < 5e-10
    return dict(channel='N' if neumann else 'D', k=k, record='t' if linear else '1',
                inside=inside, end_term=end, exact=exact, through_q37=partial,
                smooth_tail=smooth, oscillatory_tail=osc, spectral=value,
                abs_error=err, rel_error=err/exact, repeat_relative=repeat,
                max_record_error=record_err, repeat_record=repeat_record)


def main():
    rows = [check(k, n, lin) for lin in (False, True) for n in (True, False)
            for k in (.5, 1., 2., 4., 8.)]
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f'{v:.16g}' if isinstance(v, (np.floating, float)) else v
                             for k, v in row.items()})
    for key in ('abs_error', 'rel_error', 'repeat_relative', 'max_record_error', 'repeat_record'):
        print(key, max(row[key] for row in rows))


if __name__ == '__main__':
    main()
