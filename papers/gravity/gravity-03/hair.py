"""Static axial costs on a scalar-supported AdS4 black brane.

Run python hair.py. Units L=b_h=1. All records are synthetic and the
common beta A factor is divided out. No mass or source interpretation is
assigned to the scalar fall-off. The potential is fixed by this profile.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp, quad


C = 1/(2*(1-np.sqrt(2.)*np.arctan(1/np.sqrt(2.))))
Z = np.array([.25, .5, 1., 1.5, 2.])
SETTINGS = dict(method='DOP853', rtol=1e-13, atol=1e-15, max_step=.008,
                dense_output=True)


def q(b):
    return 1+b*b/2


def f(b):
    return 1-2*C*(b-np.sqrt(2.)*np.arctan(b/np.sqrt(2.)))


def speed(b):
    return q(b)*f(b)


def phi(b):
    return 2*np.sqrt(2.)*np.arcsinh(b/np.sqrt(2.))


def potential(b):
    # U(phi) after b=sqrt(2) sinh(phi/(2 sqrt(2))).
    return -2*q(b)*((3+b*b/2)*f(b)+C*b**3)


def derivative(fun, b):
    return fun(b+1.e-20j).imag/1.e-20


def field_checks():
    b = np.linspace(.01, .99, 199)
    np.testing.assert_allclose(C*quad(lambda x: x*x/q(x), 0, 1)[0], 1., atol=1e-14, rtol=0.)
    np.testing.assert_allclose(derivative(phi, b)**2, 4/q(b), atol=5e-15, rtol=0.)
    assert np.all(f(b) > 0) and abs(f(1.)) < 1.e-14
    # Metric exp(2P)(-dt²+dz²)+exp(2B)(dx²+dy²). Prime means d/dz.
    def B1(x):
        return -speed(x)/x
    def P1(x):
        return B1(x)-C*x*x/2
    Bp, Pp = B1(b), P1(b)
    Bpp, Ppp = (speed(b)*derivative(fn, b) for fn in (B1, P1))
    inv = b*b/f(b)
    Rt = -inv*(Ppp+2*Pp*Bp)
    Rx = -inv*(Bpp+2*Bp**2)
    Rz = -inv*(Ppp+2*Bpp-2*Pp*Bp+2*Bp**2)
    stress = potential(b)/2
    grad = speed(b)*derivative(phi, b)
    einstein = np.max(np.abs([Rt-stress, Rx-stress, Rz-stress-.5*inv*grad**2]))
    assert np.min(Rz-Rt) >= 0
    # Box phi=b^4 q d_b(b^-2 q f phi_b). Differentiate U separately.
    box = b**4*q(b)*derivative(lambda x: 2*np.sqrt(q(x))*f(x)/x**2, b)
    rhs = derivative(potential, b)/derivative(phi, b)
    exact = -b*np.sqrt(q(b))*((4+b*b)*f(b)+2*C*b**3)
    scalar = np.max(np.abs([box-rhs, box-exact]))
    assert max(einstein, scalar) < 5.e-12
    return einstein, scalar


def optical():
    # The zero-momentum record is integrated without using log f.
    def eq(z, state):
        b, R, vacuum = state
        return speed(b), b*b/2, 1-vacuum**3
    sol = solve_ivp(eq, (0., max(Z)+.01), [0., 0., 0.], **SETTINGS)
    assert sol.success
    b, R, vacuum = sol.sol(Z)
    h = .001
    vals = [sol.sol(Z+j*h)[1] for j in (-2, -1, 1, 2)]
    slope = (vals[0]-8*vals[1]+8*vals[2]-vals[3])/(12*h)
    recovered = np.sqrt(2*slope)
    assert max(abs(recovered-b)) < 2.e-10
    assert max(abs(f(b)-np.exp(-2*C*R))) < 1.e-12
    return b, R, recovered, vacuum


def axial(k, b, cutoff):
    # In variable b, (h X_b)_b=D X where h=q f and D=h_b/b+k²/q.
    # Near b=1 write h=C x+H2 x², D=D0+D1 x and r=1+d x+e x²
    # with x=1-b. The growing solution is logarithmically divergent.
    def eq(u, state):
        val, slope = state[:2]
        h1 = u*f(u)-C*u*u
        D = f(u)-C*u+k*k/q(u)
        rhs = (D*val-h1*slope)/speed(u)
        if len(state) == 2:
            return slope, rhs
        return slope, rhs, -u*val/q(u)
    x = cutoff
    H2 = -C*(1+1/(2*q(1.)))
    D0 = k*k/q(1.)-C
    D1 = C/q(1.)+C+k*k/q(1.)**2
    d = D0/C
    e = ((D0-2*H2)*d+D1)/(4*C)
    tail = x/q(1.)+x*x*(d-1+1/q(1.))/(2*q(1.))
    reg = solve_ivp(eq, (1-x, 0.), [1+d*x+e*x*x, -d-2*e*x, tail], **SETTINGS)
    left = solve_ivp(eq, (0., max(b)), [0., 1.], **SETTINGS)
    assert left.success and reg.success
    r, rb, _ = reg.sol(b)
    y, yb = left.sol(b)
    # (b' r-b r')'=-k² f b r. Hence W/k² = integral_0^1 b r/q db.
    # This avoids cancellation at small k. Check W directly at every depth.
    scaled = reg.y[2, -1]
    wr = speed(b)*(yb*r-y*rb)
    werr = max(np.max(abs(wr-k*k*scaled)), abs(reg.y[0,-1]-k*k*scaled))
    assert werr < 5.e-12 and min(r) > 0 and min(y) > 0
    return .5*scaled*y/r, werr


def main():
    einstein, scalar = field_checks()
    b, R, recovered, vacuum = optical()
    star = .5/C
    print('C, S*, Einstein and scalar residuals', C, star, einstein, scalar)
    rows = []
    for k in [.5/2**j for j in range(9)]:
        S, err = axial(k, b, 1.e-5)
        repeat, _ = axial(k, b, 5.e-6)
        # Evaluate the local finite-k proxy at each fixed positive depth.
        estimate = np.exp(-R/S)
        print(k, max(abs(S/star-1)), max(abs(estimate-f(b))), max(abs(S-repeat)))
        assert max(abs(S-repeat)) < 2.e-11
        for i, z in enumerate(Z):
            rows.append(dict(k=k, z=z, b=b[i], b_recovered=recovered[i],
                             f=f(b[i]), vacuum_b=vacuum[i], vacuum_f=1-vacuum[i]**3,
                             R=R[i], S=S[i], S_limit=star, S_rel=abs(S[i]/star-1),
                             f_proxy=estimate[i], f_abs=abs(estimate[i]-f(b[i])),
                             b_abs=abs(recovered[i]-b[i]), repeat_abs=abs(S[i]-repeat[i]),
                             W_error=err, Einstein_error=einstein, scalar_error=scalar))
    assert max(abs(S/star-1)) < 1.e-4 and max(abs(estimate-f(b))) < 1.e-4
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f'{v:.14g}' for key, v in row.items()})


if __name__ == '__main__':
    main()
