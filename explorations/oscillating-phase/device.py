"""D257. Synthetic response checks only. Run with Python, SciPy, NumPy and mpmath."""
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp


def driven(w, a):
    """One drive period, w = omega/Omega, a = g_c A/Omega. Start in |->."""
    T = 2*np.pi

    def rhs(t, y):  # Interaction picture, unapproximated cosine
        v = a*np.cos(t)*np.exp(1j*w*t)
        return -1j*np.array([v*y[1], v.conjugate()*y[0]])

    sol = solve_ivp(rhs, (0, T), [0j, 1+0j], method="DOP853", rtol=2e-13, atol=2e-15)
    assert sol.success
    e, g = sol.y[:, -1]*np.exp(1j*np.array([-1, 1])*w*T/2)
    assert abs(abs(e)**2 + abs(g)**2 - 1) < 1e-12
    # Traceless Hamiltonian implies det U = 1. Follow the bare ground eigenphase.
    u = np.array([[g.conjugate(), e], [-e.conjugate(), g]])
    eig = np.linalg.eigvals(u)*np.exp(-1j*w*T/2)
    assert np.min(abs(eig-1)) < 0.1*np.max(abs(eig-1))
    shift = 2*np.angle(eig[np.argmin(abs(eig-1))])/T
    return shift/(w*a*a), abs(e/a)**2


def quantised(w, a, n=3):
    """Vacuum-subtracted gap from a finite oscillator with 2 levels per occupation."""
    j = np.arange(n+5)
    bare = (j[:, None] + w*np.array([0.5, -0.5])).ravel()
    lower = np.diag(np.sqrt(j[1:]), 1)
    vertex = np.kron(lower + lower.T, [[0, 1], [1, 0]])
    values, states = np.linalg.eigh(np.diag(bare) + a/(2*np.sqrt(n))*vertex)
    weights = abs(states[[0, 1, 2*n, 2*n+1]])**2
    assert np.all(weights.max(axis=1) > 0.99)
    e0, g0, en, gn = values[weights.argmax(axis=1)]
    return ((en-gn)-(e0-g0))/(w*a*a)


def check_drive():
    for w in (0.7, 1.4, 2.001, 3.001):
        frequencies = np.array([w-1, w+1])
        target = np.array([1/(w*w-1),
                           abs(np.sum(np.expm1(2j*np.pi*frequencies)/frequencies)/2)**2])
        coarse = np.array(driven(w, 0.002))
        fine = np.array(driven(w, 0.001))
        limit = (4*fine - coarse)/3  # Remove leading finite-amplitude bias
        np.testing.assert_allclose(limit, target, rtol=2e-6, atol=2e-10)
        fock = (4*quantised(w, 0.001)-quantised(w, 0.002))/3
        np.testing.assert_allclose(fock, target[0], atol=1e-8, rtol=0)
        print(f'w={w:g}  fractional coefficient {limit[0]:.9g}  '
              f'Fock {fock:.9g}  P/a^2 {limit[1]:.9g}  error {max(abs(limit-target)):.2g}')


def check_gaps():
    def gaps(me, mp_, alpha):
        mr = 1/(1/me+1/mp_)
        return np.array([mr*alpha**2, mr**3*alpha**4/(me*mp_)])

    step = 1e-4
    for mass, charge, target in [(1, 0, [1, 1]), (0, 1, [2, 4])]:
        def at(x):
            return gaps(np.exp(x*mass), 1836*np.exp(x*mass), np.exp(x*charge)/137)
        slopes = np.log(at(step)/at(-step))/(2*step)
        np.testing.assert_allclose(slopes, target, rtol=1e-10)
        print('optical, hyperfine slopes', slopes)


def check_counts():
    # Integrate the retarded kernel and two separate exponential rates in SI.
    with mp.workdps(120):
        c, R, v, cs = 299792458, mp.mpf('0.1'), mp.mpf('0.01'), 5000
        G, M, alpha = mp.mpf('6.67430e-11'), 10, mp.mpf('1e-6')
        s, omega = mp.mpf(cs)/c, mp.pi*cs/R
        def kernel(y):
            return (3*s*s - (1-3*s*s)*mp.cos(mp.pi*y))/2
        Q = -3*alpha*G*M*v/(R*c*c*omega)*mp.quad(
            lambda y: kernel(y)*mp.cos(mp.pi*s*y), [-1, 1])
        power = c**3*(omega*Q)**2/(2*G*alpha)
        a, b = 2*R, 4*R
        B = Q/b-Q/a
        def count(r):
            return mp.quad(lambda t: mp.exp(Q*mp.sin(t)/r), [0, 2*mp.pi])
        D = count(b)/count(a)-1
        assert abs(D/B**2 + mp.mpf(3)/4) < mp.mpf('1e-22')
        for value, expected in zip([Q, power, B, D],
                                   ['-7.89031e-48','3.10066e-43','1.973e-47','-2.918e-94']):
            assert abs(value/mp.mpf(expected)-1) < mp.mpf('0.00025')
        print('Q (m), P (W), B, D', *(mp.nstr(x, 9) for x in (Q, power, B, D)))


if __name__ == '__main__':
    check_drive()
    check_gaps()
    check_counts()
