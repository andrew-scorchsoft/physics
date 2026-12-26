"""Smooth Einstein-scalar exteriors with identical initial shear costs.

Run python twins.py with NumPy and SciPy to regenerate twins.csv.
Synthetic solutions, L=b_h=1. The canonical action is R-(d phi)^2/2-U.
The potentials coincide on an initial scalar interval and differ beyond
it. No common globally analytic theory or stability claim is intended.

Set X=1-f, Y=b^3, q=b'/f=Y_X/lambda, gamma=4 pi T. A prime refers to
optical distance Z. The coordinate w=X^(1/3) removes the boundary power.
Write A=Y/X, J=w q_X. Einstein's equations then give

    b=w A^(1/3),     w'=gamma f A^(2/3)/3,
    phi_w=6 sqrt(J/(gamma A)),    U=2 q [(b q_b-3 q) f-gamma b^3].

For X<=Xc, A=lambda+a w^2 and J=10 a/(9 lambda). Thus b and phi have
positive derivatives at w=0, and U(phi) is analytic there, beginning
-6-phi^2+O(phi^4). The added profile is flat to all orders at Xc. Its
second derivative is nonnegative for n>=2, so J>0 all the way to the
horizon. The strictly increasing scalar defines U(phi) without branches.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


LAM, A2, XC = .75, .1, .75
GAMMA = 3/LAM
WC = XC**(1/3)
ORDERS = (2, 4, 8, 16, 32, 64)


def profile(w, n):
    """Return Y/X, q and w q_X, including the analytic endpoint w=0."""
    x = w**3
    A = LAM+A2*w*w
    q = 1+5*A2*w*w/(3*LAM)
    J = 10*A2/(9*LAM)
    t = (x-XC)/(1-XC)
    if t.real > 0:
        # All derivatives used here multiply exp(-n/t) by finite powers.
        # Below floating-point range the continuation is numerically flat.
        exponent = n*(1-1/t)
        if exponent.real > -730:
            p = (1-LAM-A2)*np.exp(exponent)
            A += p/x
            q += n*p/(LAM*(1-XC)*t**2)
            J += w*n*p*(n-2*t)/(LAM*(1-XC)**2*t**4)
    return A, q, J


def geometry(w, n):
    A, q, J = profile(w, n)
    b = w*A**(1/3)
    f = 1-w**3
    speed = GAMMA*f*A**(2/3)/3
    phi_w = 6*np.sqrt(J/(GAMMA*A))
    U = 2*((GAMMA*w*w*A*J-3*q*q)*f-GAMMA*q*b**3)
    return b, f, speed, phi_w, U


def integrate(fun, w):
    return quad(fun, 0., w, points=[WC] if w > WC else None,
                epsabs=5e-13, epsrel=5e-13)[0]


def checks(n):
    """Complex-step derivatives of the two metric exponents and scalar."""
    def jets(w):
        b, f, speed, phi_w, U = geometry(w, n)
        # exp(2P)(-dt^2+dZ^2) + exp(2B)(dx^2+dy^2)
        Bz = -profile(w, n)[1]*f/b
        Pz = Bz-GAMMA*b*b/2
        return np.array([b, Bz, Pz, phi_w*speed/b**2, U])

    worst = np.zeros(3)
    # Resolve the rapidly varying continuation as well as the common part.
    samples = np.r_[np.linspace(.01, WC, 120),
                    (1-(1-XC)*np.geomspace(1., 1e-5, 300))**(1/3)]
    for w in samples:
        A, q, J = profile(w, n)
        b, f, speed, phi_w, U = geometry(w, n)
        assert min(q, J, speed, phi_w) > 0
        _, Bz, Pz, _, _ = jets(w)
        bz, Bzz, Pzz, flux_z, Uz = speed*jets(w+1e-20j).imag/1e-20
        Rt = -b*b/f*(Pzz+2*Pz*Bz)
        Rx = -b*b/f*(Bzz+2*Bz**2)
        Rz = -b*b/f*(Pzz+2*Bzz-2*Pz*Bz+2*Bz**2)
        grad = (phi_w*speed)**2*b*b/(2*f)
        residual = max(abs(Rt-U/2), abs(Rx-U/2), abs(Rz-U/2-grad))
        box = b**4/f*flux_z
        U_phi = Uz/(phi_w*speed)
        worst = np.maximum(worst, [abs(bz-q*f), residual/(1+abs(U/2)+grad),
                                    abs(box-U_phi)/(1+abs(box)+abs(U_phi))])
    assert max(worst) < 2e-10
    return worst


def threshold(n):
    # For V_k=b''/b+k^2 f the sign change at a finite probe occurs
    # at k^2=-b''/(b f). Compare to the exact horizon limit gamma q_h.
    w = (1-1e-9)**(1/3)
    b, f, speed, _, _ = geometry(w, n)
    y = w+1e-20j
    bzz = speed*(profile(y, n)[1]*(1-y**3)).imag/1e-20
    return -bzz/(b*f)


def main():
    zc = integrate(lambda x: 1/geometry(x, 2)[2], WC)
    phic = integrate(lambda x: geometry(x, 2)[3], WC)
    Z = np.linspace(0., 2*zc, 101)
    print('Zc, gamma Zc, phi_c, R_c/(beta A)', zc, GAMMA*zc, phic,
          -np.log1p(-XC)/(2*GAMMA))
    rows = []
    for n in ORDERS:
        def rhs(z, state):
            b, _, speed, _, _ = geometry(state[0], n)
            return speed, b*b/2

        # Integrate R/(beta A) in optical distance without using -log f.
        sol = solve_ivp(rhs, (0., Z[-1]), [0., 0.], t_eval=Z, method='DOP853',
                        rtol=1e-13, atol=2e-15, max_step=zc/300)
        assert sol.success
        w, cost = sol.y
        f = 1-w**3
        assert min(f) > 0 and abs(w[50]-WC) < 2e-13
        assert max(abs(2*GAMMA*cost+np.log(f))) < 5e-11
        if n == ORDERS[0]:
            reference = cost.copy()
        delta = abs(cost-reference)
        assert max(delta[:51]) < 1e-13
        if n > ORDERS[0]:
            assert max(delta[51:]) > 1e-6

        def field(x):
            return integrate(lambda t: geometry(t, n)[3], x)

        phih = field(1.)
        # Compare U at one and the same scalar value in every solution.
        wprobe = brentq(lambda x: field(x)-phic-.2, WC, 1., xtol=1e-14)
        Uprobe = geometry(wprobe, n)[4]
        slope = LAM+5*A2/3+(1-LAM-A2)*n/(1-XC)
        v2 = 3/(4*slope)
        k2 = GAMMA*profile(1., n)[1]
        probe = threshold(n)
        assert abs(k2*v2-GAMMA**2/4) < 2e-13 and abs(probe/k2-1) < 1e-6
        errors = checks(n)
        print(n, 'vB, k1^2, threshold_rel, Uprobe, phi_h, residuals',
              np.sqrt(v2), k2, abs(probe/k2-1), Uprobe, phih, *errors)
        for i, z in enumerate(Z):
            rows.append([n, z/zc, z, GAMMA*z, 1-f[i], geometry(w[i], n)[0],
                         cost[i], delta[i], slope, v2, np.sqrt(v2), k2, probe,
                         phic, phih, Uprobe, *errors])

    with Path(__file__).with_suffix('.csv').open('w', newline='') as out:
        table = csv.writer(out, lineterminator='\n')
        table.writerow('n Z_over_Zc Z gammaZ X b R_over_betaA abs_delta_vs_n2 '
                       'Yprime_h vB_squared vB k1_squared k2_probe '
                       'phi_c phi_h U_at_phi_c_plus_02 speed_abs Einstein_scaled '
                       'scalar_scaled'.split())
        table.writerows([[f'{x:.14g}' for x in row] for row in rows])


if __name__ == '__main__':
    main()
