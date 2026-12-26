"""Adversarial checks of the raw-current lapse estimate. Run python stability.py.

The controls are r and t=p/(1+p). Starting at B=f=1, each stage first
increases p at fixed r, then r at fixed p. These are exact continuous
ramps. The comparison at each stage holds the physical r increments
fixed. Reverse differentiation of the finite maps is independent of the
continuous proof. Finite changes are recomputed using decimal arithmetic.
The optimisation is a stress test, not a proof of a global upper bound.
"""
import csv
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution


def path(parameters, H):
    """Positive increments of log B and -log f, with unused budget allowed."""
    values = np.asarray(parameters)
    weights, ds = np.split(values, 2, axis=0)
    increments = np.log(H)*weights/np.maximum(1., weights.sum(axis=0))
    B = np.exp(np.cumsum(increments, axis=0))
    f = np.exp(-np.cumsum(ds, axis=0))
    before = np.concatenate((np.ones_like(f[:1]), f[:-1]), axis=0)
    dr = B*ds
    dp = -B*np.expm1(-increments)/before
    return dr, dp, B, f, before


def sensitivity(parameters, H):
    """Compute the row norm of df_final/d(t_1,...,t_n) at fixed dr.

    B_i=B_previous+f_previous*dp_i and f_i=f_previous*exp(-dr_i/B_i).
    The cumulative derivative is the difference of two successive
    increment derivatives, multiplied by (1+p_i)^2 for raw data.
    """
    dr, dp, B, f, before = path(parameters, H)
    adj_f = 1.
    adj_B = 0.
    grad_dp = np.zeros_like(dp)
    for i in range(len(f)-1, -1, -1):
        adj_B = adj_B+adj_f*f[i]*dr[i]/B[i]**2
        grad_dp[i] = adj_B*before[i]
        adj_f = adj_f*f[i]/before[i]+adj_B*dp[i]
    grad_dp[:-1] -= grad_dp[1:]
    grad_t = grad_dp*(1+np.cumsum(dp, axis=0))**2
    assert np.min(grad_t) >= -2.e-11*H
    return abs(grad_t).sum(axis=0)


def finite_change(parameters, H):
    """Re-evaluate two paths in high precision after a common raw shift."""
    dr, dp, B, f, _ = path(parameters, H)
    with localcontext() as ctx:
        ctx.prec = 65
        p = Decimal(0)
        raw = []
        for step in dp:
            p += Decimal(float(step))
            raw.append(p/(1+p))
        def final(shift):
            p_previous = Decimal(0)
            lapse = factor = Decimal(1)
            for r_step, level in zip(dr, raw):
                t = level-shift
                p_new = t/(1-t)
                assert p_new >= p_previous
                factor += lapse*(p_new-p_previous)
                lapse *= (-Decimal(float(r_step))/factor).exp()
                p_previous = p_new
            assert float(factor) <= H*(1+1.e-12)
            return lapse
        base = final(Decimal(0))
        assert abs(float(base)/f[-1]-1) < 1.e-12 and B[-1] <= H*(1+1.e-12)
        tiny = min(raw[0], 1-raw[-1])*Decimal('1e-8')
        large = min(raw[0], 1-raw[-1])*Decimal('.5')
        return (float(1-raw[-1]), float((base-final(tiny))/tiny), float(large),
                float((base-final(large))/large))


def optimise(H, n, spread, seed):
    # The spread restriction forces repeated non-negligible changes of
    # both controls. The open search permits nearly simultaneous p ramps.
    bounds = [(.35 if spread else 1.e-6, 1.)]*n
    bounds += [(.12 if spread else 0., 3.)]*n
    result = differential_evolution(
        lambda x: -sensitivity(x, H), bounds, seed=seed, popsize=8,
        maxiter=90, updating='deferred', vectorized=True, polish=True,
        tol=1.e-9, atol=1.e-11)
    return result.x, result.nit


def verify(label, H, params, iterations):
    gain = float(sensitivity(params, H))
    gap, tiny_gain, step, finite_gain = finite_change(params, H)
    limit = H/np.e
    assert gain <= limit*(1+1.e-11) and finite_gain <= limit*(1+1.e-11)
    assert abs(gain-tiny_gain) < 1.e-6*limit
    if label == 'saturating':
        assert abs(gain/limit-1) < 2.e-14
    return dict(case=label, H=H, stages=len(params)//2, iterations=iterations,
                one_minus_last_t=gap, gain=gain, limit=limit, ratio=gain/limit,
                small_step_gain=tiny_gain, finite_step=step, finite_gain=finite_gain,
                finite_ratio=finite_gain/limit)


def main():
    rows = []
    rng = np.random.default_rng(731)
    for H in (1.01, 2., 7., 50.):
        # One p ramp up to H-1 followed by dr=H is the predicted extremiser.
        rows.append(verify('saturating', H, np.array([1., 1.]), 0))
        for n in (3, 8):
            for spread in (False, True):
                params, it = optimise(H, n, spread, int(rng.integers(1, 2**30)))
                label = 'spread' if spread else 'open'
                rows.append(verify(label, H, params, it))
        # Long paths force the raw observation extremely close to 1.
        controls = rng.uniform(.01, 1., (64, 4096))
        gains = sensitivity(controls, H)
        assert max(gains) <= H/np.e*(1+1.e-11)
        rows.append(verify('deep', H, controls[:, np.argmax(gains)], 0))
        # A late increase in B challenges the estimate where a binary64
        # evaluation of p/(1+p) would round exactly to one.
        rows.append(verify('late', H, np.array([1.e-6, 1., 60., 1.]), 0))
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:v if k == 'case' else f'{v:.15g}' for k, v in row.items()})
    for label in ('saturating', 'open', 'spread', 'deep', 'late'):
        subset = [row for row in rows if row['case'] == label]
        print(label, 'largest ratios', max(row['ratio'] for row in subset),
              max(row['finite_ratio'] for row in subset))


if __name__ == '__main__':
    main()
