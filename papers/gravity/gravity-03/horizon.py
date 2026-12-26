"""Four-point test for a planar AdS4 Schwarzschild exterior, horizon u=1.

Run python horizon.py. All numbers are synthetic and dimensionless.
The coordinate s=M_0 is exact in this experiment. Only the second channel
H=M_k is perturbed. A four-point result is a constant-potential equivalent
on a finite interval, not a guaranteed estimate at its midpoint.

Let f=1-u^3=du/dz, a=1/u, c²=f. For y~z² at the boundary write y=u² P.
The horizon-regular solution r=F/u tends to a constant. It has finite
exterior energy but is not square integrable on the whole optical half-line.
The Wronskian y' r-y r'=3 F(0) gives
M_k = 3 F(0) y/(2 r) = (9/2) F(0)² integral_0^z u²/F² dz.
At k=0, F=1, s=-(3/2) log f, ds/dz=(9/2) u².
"""
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss


K = 2.
EPS = 1.e-6
CENTRES = (1.5, 4., 8.)
STEPS = (.5, .25, .125, .0625, .03125, .015625)
OFFSETS = np.array([-1.5, -.5, .5, 1.5])


def radius(s):
    return np.cbrt(-np.expm1(-2*s/3))


def potential(s):
    """True potential difference in s. It decreases strictly on s>0."""
    return K*K*np.exp(-2*s/3)/(4.5*radius(s)**2)**2


def solutions(k, cutoff):
    """Two independently initialised zero-energy solutions in u."""
    k2, h = k*k, cutoff
    def horizon(u, v):
        F, dF = v
        return dF, (k2*F+(2/u+u*u)*dF)/(1-u**3)
    def boundary(u, v):
        P, dP = v
        return dP, ((k2+9*u)*P-(4/u-7*u*u)*dP)/(1-u**3)
    # F=1+b x+d x²+e x³+... at x=1-u. P=1+k²u²/10+u³/2+... at u=0.
    b, d = k2/3, k2*k2/36
    e = ((k2+6)*d-3*b)/27
    opts = dict(method='DOP853', dense_output=True, rtol=4.e-14, atol=2.e-15,
                max_step=.005)
    right = solve_ivp(horizon, (1-h, h),
                      [1+h*(b+h*(d+h*e)), -b-h*(2*d+3*h*e)], **opts)
    left = solve_ivp(boundary, (h, 1-h),
                     [1+h*h*(k2/10+h/2), h*(k2/5+1.5*h)], **opts)
    assert right.success and left.success
    # F=F0 (1-k²u²/2)+O(u³). Eliminate the cubic with the derivative.
    F, dF = right.y[:, -1]
    F0 = (F-h*dF/3)/(1-k2*h*h/6)

    def H(s):
        u = radius(s)
        assert np.all((u >= h) & (u <= 1-h))
        F, dF = right.sol(u)
        P, dP = left.sol(u)
        assert min(F) > 0 and min(P) > 0
        W = (1-u**3)*(3*P*F+u*(dP*F-P*dF))
        assert max(abs(W/(3*F0)-1)) < 3.e-10
        return 1.5*F0*u**3*P/F

    # Independent quadrature of (9/2)F0² integral u²/F² dz.
    # Integrate first in u near zero and then in s to avoid the horizon pole.
    nodes, weights = leggauss(40)
    base = .4
    u = h+(base-h)*(nodes+1)/2
    initial = 1.5*h**3+2.25*(base-h)*weights @ (
        u**2/(1-u**3)*(F0/right.sol(u)[0])**2)
    s0 = -1.5*np.log1p(-base**3)
    def integral(s):
        assert s > s0
        length = (s-s0)/40
        sub = s0+length*(np.arange(40)[:, None]+(nodes+1)/2)
        v = radius(sub.ravel())
        vals = (F0/right.sol(v)[0])**2
        return initial+.5*length*np.sum(vals.reshape(40, -1) @ weights)
    return H, integral, F0


def ratio(H):
    a, b, c, d = H
    if not (a < b < c < d):
        raise ValueError('The four measurements must be strictly increasing')
    return ((c-a)/(b-a))*((d-b)/(d-c))


def equivalent(C, step):
    # asinh(sqrt(C/4-1)) = acosh(sqrt(C)/2) for C>=4.
    # Values below four exclude a nonnegative potential for exact input.
    if C < 4.:
        raise ValueError('No nonnegative constant potential fits this ratio')
    return (np.arcsinh(np.sqrt((C-4)/4))/step)**2


def transfer_ratio(nodes):
    """Independent forward check without M or differentiating its samples.

    If D(s,s0) solves D''=Q D with unit inward slope at s0, then C is the
    product D(c,a)/D(b,a) times D(b,d)/D(c,d). Integrate in both directions.
    """
    def propagator(start, near, far):
        def rhs(s, state):
            return state[1], potential(s)*state[0]
        out = solve_ivp(rhs, (start, far), (0., np.sign(far-start)),
                        t_eval=(near, far), method='DOP853', max_step=abs(far-start)/16,
                        atol=1e-16, rtol=5.e-14)
        assert out.success and min(out.y[0]) > 0
        return out.y[0, 1]/out.y[0, 0]
    a, b, c, d = nodes
    return propagator(a, b, c)*propagator(d, c, b)


def differences(H, step):
    """Centred polynomial differences at the midpoint of the same quartet."""
    a, b, c, d = H
    d1 = (27*(c-b)-(d-a))/(24*step)
    d2 = ((a-b)+(d-c))/(2*step**2)
    d3 = ((d-c)-2*(c-b)+(b-a))/step**3
    return .75*(d2/d1)**2-.5*d3/d1


def check(s, step, forward, repeat):
    nodes = s+step*OFFSETS
    H = forward(nodes)
    C = ratio(H)
    q = equivalent(C, step)
    qmin, qmax = potential(nodes[[3, 0]])
    assert qmin <= q <= qmax
    local = transfer_ratio(nodes)
    assert abs(C-local) < 1.e-9
    # ±EPS errors on H only. The four uncertainty intervals are disjoint.
    # C increases with a and c and decreases with b and d, so its extrema
    # are opposite alternating corners. Check all sixteen corners as well.
    assert np.all((1+EPS)*H[:-1] < (1-EPS)*H[1:])
    corners = [H*(1+EPS*np.asarray(signs)) for signs in product((-1, 1), repeat=4)]
    ratios = [ratio(row) for row in corners]
    lower = ratio(H*(1+EPS*np.array([-1, 1, -1, 1])))
    upper = ratio(H*(1+EPS*np.array([1, -1, 1, -1])))
    assert lower == min(ratios) and upper == max(ratios)
    # Intersect with C>=4. A zero lower limit denotes loss of resolution.
    lo, hi = equivalent(max(4., lower), step), equivalent(upper, step)
    fd = [differences(row, step) for row in corners]
    assert lo <= q <= hi
    again = repeat(nodes)
    return dict(k=K, s=s, step=step, u=radius(s), Ha=H[0], Hb=H[1], Hc=H[2], Hd=H[3],
                Q_min=qmin, Q_centre=potential(s), Q_max=qmax, C=C, Q_equiv=q,
                Q_fd=differences(H, step), rel_noise=EPS, C_low=lower, C_high=upper,
                Q_low=lo, Q_high=hi, fd_corner_min=min(fd), fd_corner_max=max(fd),
                C_vs_transfer=abs(C-local), repeat_H_rel=max(abs(again/H-1)),
                repeat_Q_abs=abs(equivalent(ratio(again), step)-q))


def main():
    forward, integral, F0 = solutions(K, 1.e-5)
    repeat, _, _ = solutions(K, 5.e-6)
    zero, _, _ = solutions(0., 1.e-5)
    test = np.array(sorted(set(s+d*v for s in CENTRES for d in STEPS for v in OFFSETS)))
    err0 = max(abs(zero(test)/test-1))
    errk = max(abs(np.array([integral(s) for s in test])/forward(test)-1))
    assert max(err0, errk) < 2.e-10
    rows = [check(s, h, forward, repeat) for s in CENTRES for h in STEPS]
    assert max(r['repeat_H_rel'] for r in rows) < 2.e-10
    print('F(0), maximum M0 error and integral error (relative)', F0, err0, errk)
    print('Largest cross-ratio difference from direct propagation',
          max(r['C_vs_transfer'] for r in rows))
    print('Largest change in equivalent potential on halving the endpoint cutoff',
          max(r['repeat_Q_abs'] for r in rows))
    for row in rows:
        print(*(f"{row[k]:.9g}" for k in
                ('s', 'step', 'Q_centre', 'Q_equiv', 'Q_low', 'Q_high', 'Q_fd')))
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f'{val:.16g}' for key, val in row.items()})


if __name__ == '__main__':
    main()
