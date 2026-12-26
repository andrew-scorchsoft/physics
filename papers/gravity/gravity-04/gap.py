"""Check a gap in the current data on the undeformed branch of pair.py.

Run python gap.py to regenerate gap.csv. The deformation keeps v=db/dz,
hence every shear cost r. It matches the normalised dynamic current cost p
before and after the gap (therefore also tau=p/(1+p)), as well as the
regular DC response. It does not match p inside. Changing the horizon value
of q changes the shock speed. The scalar couplings are reconstructed for
these branches. Only the reference profile comes from pair.py.

Set y=exp(J)-1 and d=B-B_* where B=C0/C. In the tail, B_b=B_{*,b}/(1+y)
gives equal p' since B'=fp'. At b=1, v/(1-b) tends to gamma and
d/(1-b) tends to y B_{*,b}/(1+y). Since C_{*,b}(1)=-1 these give the
finite starting derivative y_b(1)=-y(1)/gamma. Integrate the differences
backwards to avoid subtracting nearly identical fields at the horizon.

In the gap, replace y by w*y + eta*4*w*(1-w), with w a smooth step whose
derivatives vanish at both ends. Integration by parts gives
    p = B/f - 1 - C0 integral b^2/(f v) db.
The endpoint B/f is independent of eta. Thus one linear equation for eta
matches p at the end of the gap. To check this separately we differentiate
samples of J using a quintic spline, reconstruct the matter couplings and
integrate p'=Q^2 C0/(Z C^2) directly. No p or p' value is copied across the
gap. Three mesh sizes check sensitivity to numerical differentiation.
The spline serves only to check the smooth profile numerically.

In the CSV, z is the half-duration. At b=1, infinite z,r,p and their
differences are left blank. The finite limiting rates and DC conductivity
remain defined. All rates use optical z, whereas derivatives with subscript
b use the areal coordinate. The units are b_h=1 and Q=2. The DC column is
A times the regular (momentum-subtracted) conductivity Z_h/H^2. Positivity
checks on grids supply numerical evidence only.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, simpson, solve_ivp
from scipy.interpolate import make_interp_spline
from scipy.special import expit

from pair import A, C0, GAMMA, H, Q, background


BA, BB = .35, .85
SHIFT = 3.e-5


def base(b):
    q, f = background(b)
    C = C0-4*b+b**3
    v = q*f
    vb = A*b*q*v-b*b*C
    B = C0/C
    Bb = B*(4-3*b*b)/C
    return q, f, C, v, vb, B, Bb


def tail(shift=SHIFT,lower=BA):
    def flow(b, state):
        y, d = state
        _, _, _, v, _, B, Bb = base(b)
        yb = -y/GAMMA if b == 1 else -(1+y)*b*b*C0*d/(v*B*(B+d))
        return yb, -y*Bb/(1+y)

    ode = solve_ivp(flow, [1, lower], [np.expm1(shift), 0.], method='DOP853',
                    rtol=2.e-13, atol=2.e-17, max_step=.005, dense_output=True)
    assert ode.success
    return ode.sol


def step(b):
    t = (b-BA)/(BB-BA)
    with np.errstate(divide='ignore'):
        return expit(1/(1-t)-1/t)


def splice(sol, cells, tune=True):
    b = np.linspace(BA, BB, cells//2+1)
    _, f, _, v, _, B, _ = base(b)
    y, d = sol(b)
    w = step(b)
    weight = C0*b*b/(f*v)
    endpoint = ((1+y[-1])*d[-1]+y[-1]*B[-1])/f[-1]
    offset = endpoint-simpson(weight*w*y, x=b)
    eta = offset/simpson(weight*4*w*(1-w), x=b) if tune else 0.

    b = np.linspace(0., 1., cells+1)
    y = np.zeros_like(b)
    y[b > BA] = sol(b[b > BA])[0]
    inside = (b > BA) & (b < BB)
    w = step(b[inside])
    y[inside] = w*y[inside] + eta*4*w*(1-w)
    assert np.min(y) >= 0
    return eta, offset, make_interp_spline(b, np.log1p(y), k=5)


def fields(b, spline):
    q0, f0, Cstar, v, vb, _, _ = base(b)
    # The UV branch is fixed exactly. Only differentiate away from b=0.
    J, Jb, Jbb = (np.where(b > BA, spline(b, nu=k), 0.) for k in range(3))
    u = np.where(b > BA, b, 1.)
    q = q0*np.exp(J)
    f = f0*np.exp(-J)
    C = Cstar+v*Jb/u**2
    Cb = -4+3*b*b+((vb-2*v/u)*Jb+v*Jbb)/u**2
    Z = -Q**2/(q*Cb)
    S = 4*A*q0+4*Jb/u
    assert np.min(Z) > 0 and np.min(S) > 0
    assert np.max(abs(q*f-v)) < 1.e-14
    return q, f, C, Cb, Z, S


def survey(spline, cells):
    b = np.linspace(0., 1., 2*cells+1)
    q0, _, _, v, vb, _, _ = base(b)
    q, _, C, Cb, Z, S = fields(b, spline)
    P = .5*b*b*S*C-2*b*Cb+2*C
    M = np.gradient(b*v*S-P, b, edge_order=2)-b*b*v*S
    # The common UV curvature 49/4 is bounded above by 27/2.
    # Use 1/q <= 1/q0 and phi >= b*sqrt(min S) for a grid-level check.
    with np.errstate(invalid='ignore'):
        W = 2*(v-1/q0)/b**2-vb/b+b**2*Cb*(27/4)
    W[0] = A
    W += 100*np.min(S)/np.max(q)
    assert np.min(M) > .05 and np.min(W) > 1.
    return np.min(Z), np.min(S), np.min(M), np.min(W)


def measure(spline, cells):
    # The last segment uses x=log[(1-BB)/(1-b)] so dz/dx stays finite.
    blocks = []
    x = np.linspace(0., 12., cells+1)
    for b, var, db in [(np.linspace(0., BB, 17*cells//20+1), None, 1.),
                       (1-(1-BB)*np.exp(-x), x, (1-BB)*np.exp(-x))]:
        q0, _, Cstar, v, _, _, _ = base(b)
        q, f, C, _, Z, _ = fields(b, spline)
        Zstar = Q**2/(q0*(4-3*b*b))
        rates = np.array([np.ones_like(b), C0*b*b, Q**2*C0/(Zstar*Cstar**2),
                          Q**2*C0/(Z*C**2)])
        values = cumulative_simpson(rates*db/v, x=b if var is None else var,
                                    axis=1, initial=0.)
        if blocks:
            values += blocks[-1][1:5, -1, None]
        blocks.append(np.vstack([b, values, f, Z, rates[2:]]))
    return np.hstack([blocks[0], blocks[1][:, 1:]])


def run(sol, cells):
    eta, offset, spline = splice(sol, cells)
    minima = survey(spline, cells)
    q, _, _, _, Z, _ = fields(np.array([1.]), spline)
    dc_ref = Q**2/(base(1.)[0]*H**2)
    dc = Z[0]/H**2
    speed2_ref = GAMMA/(4*base(1.)[0])
    speed2 = GAMMA/(4*q[0])
    assert abs(speed2/speed2_ref-np.exp(-SHIFT)) < 1.e-13
    assert abs(dc-dc_ref) < 1.e-8

    data = measure(spline, cells)
    b, z, r, p0, p, f, Z, rate0, rate = data
    i, j = 7*cells//20, 17*cells//20
    assert abs(b[i]-BA) < 1.e-14 and abs(b[j]-BB) < 1.e-14
    diff = np.abs(p-p0)
    peak = np.argmax(diff)
    tail_error = np.max(diff[j:])
    rate_error = np.max(abs(rate[j:]-rate0[j:]))
    assert np.max(diff[:i+1]) < 1.e-12 and i < peak < j
    assert diff[peak] > .002 and max(tail_error, rate_error) < 1.e-9
    # A control omitting the bump should leave the predicted offset in p.
    _, _, untuned = splice(sol, cells, tune=False)
    raw = measure(untuned, cells)
    mismatch = raw[4, j:]-raw[3, j:]
    assert abs(offset) > 1.e-5 and np.max(abs(mismatch-offset)) < 1.e-9
    print(f'{cells} cells, eta={eta:.8g}, untuned offset={offset:.6g}')
    print('sample minima Z, S, M, W', *(f'{x:.6g}' for x in minima))
    print(f'peak |dp|={diff[peak]:.6g} at b={b[peak]:.6g}, z={z[peak]:.6g}')
    print('tail p, rate, DC residuals',
          *(f'{x:.2g}' for x in (tail_error, rate_error, abs(dc-dc_ref))))
    print(f'z endpoints {z[i]:.7g}, {z[j]:.7g}, vB^2 {speed2_ref:.9g}, {speed2:.9g}')
    summary = [cells, SHIFT, eta, offset, speed2_ref, speed2, dc_ref, dc, *minima,
               diff[peak], tail_error, rate_error]
    rows = []
    indices = set(range(0, j+1, cells//20)) | {peak}
    indices.update(j+k*cells//4 for k in range(1, 5))
    for k in sorted(indices):
        region = 'prefix' if k <= i else ('gap' if k < j else 'tail')
        rows.append([*summary, region, b[k], z[k], r[k], p0[k], p[k],
                     p[k]-p0[k], f[k], Z[k], rate0[k], rate[k]])
    rows.append([*summary, 'horizon', 1., None, None, None, None, None, 0.,
                 dc*H**2, Q**2/(C0*dc_ref), Q**2/(C0*dc)])
    return rows


def main():
    sol = tail()
    rows = []
    for n in (1000, 2000, 4000):
        rows.extend(run(sol, n))
    headers = ('cells shift eta untuned_offset vB2_ref vB2 A_sigmaDC_ref A_sigmaDC min_Z min_S '
               'min_M min_Wcheck peak_abs_dp tail_abs_dp_max tail_abs_drate_max '
               'region b z r p_ref p dp f Z p_rate_ref p_rate').split()
    with Path(__file__).with_suffix('.csv').open('w', newline='') as dst:
        writer = csv.writer(dst, lineterminator='\n')
        writer.writerow(headers)
        for row in rows:
            assert len(row) == len(headers)
            writer.writerow(['' if x is None else x if isinstance(x, str)
                             else f'{x:.12g}' for x in row])


if __name__ == '__main__':
    main()
