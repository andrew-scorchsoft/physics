"""Theorem 3: classical harmonic wells with one shared energy distribution F(H),
decreasing in H, that match the two-point functions and linear responses of a
quantum Gibbs or ground state at every time. Then the test they can't pass."""
import numpy as np
from scipy.optimize import brentq

X, WT = np.polynomial.legendre.leggauss(60)
TH = 2 * np.pi * np.arange(16) / 16


def quantum(E, beta, A, times):
    p = np.exp(-beta * (E - E[0])) if np.isfinite(beta) else (E == E[0]).astype(float)
    p /= p.sum()
    out = []
    for t in times:
        u = np.exp(1j * E * t)
        At = [u[:, None] * a * u.conj()[None] for a in A]
        G = np.array([[np.sum(p[:, None] * x * y.T) for y in A] for x in At])
        out.append((G.real, 2 * G.imag))      # <{A(t),A}>/2 and -i<[A(t),A]>
    return p, out


def build(E, beta, A, pw=6.0):
    """Wells (weight F shared). Each: frequency w, bump centre and width in J, and
    complex amplitudes v_i plus a constant b_i, with A_i = b_i + Re(v_i g(J) e^{i th})."""
    p, _ = quantum(E, beta, A, [0.])
    n, d = len(A), len(E)
    Teff = lambda w: w / 2 / np.tanh(beta * w / 2) if np.isfinite(beta) else w / 2
    gaps = sorted({round(E[b] - E[a], 12) for a in range(d) for b in range(d) if E[b] - E[a] > 1e-9 and p[a] + p[b] > 0})
    T0 = 1 / beta if np.isfinite(beta) else gaps[0] / 4
    F = lambda e: (1 + e / (pw * T0))**-pw            # -F/F' = T0 + e/pw
    dF = lambda e: -(1 + e / (pw * T0))**(-pw - 1) / T0
    wells = []
    for w in gaps:
        zs = np.zeros((n, n), complex)
        for a in range(d):
            for b in range(d):
                if abs(E[b] - E[a] - w) < 1e-9:
                    c = np.array([x[a, b] for x in A]).conj()
                    zs += p[a] * np.outer(c, c.conj())
        xk = np.exp(-beta * w) if np.isfinite(beta) else 0.
        lam, V = np.linalg.eigh(zs * (1 + xk))
        for l, v in zip(lam, V.T):
            if l > 1e-14:
                wells.append(dict(w=w, v=v * np.sqrt(l)))
    # static part: mean mu and extra covariance K0 need n+1 wells at least
    mu = np.array([np.sum(p * np.diag(a).real) for a in A])
    C0 = sum(p[a] * np.outer([x[a, b] for x in A], np.conj([x[a, b] for x in A]))
             for a in range(d) for b in range(d) if abs(E[a] - E[b]) < 1e-9).real
    while len(wells) < n + 1:
        wells.append(dict(w=gaps[0], v=np.zeros(n, complex)))
    # normalise: integral over well of F(w J) dJ dth = 2 pi pw T0/((pw-1) w)
    vol = np.array([2 * np.pi * pw * T0 / ((pw - 1) * x['w']) for x in wells])
    Z = vol.sum(); P = vol / Z
    # functions of the well label orthogonal to 1 in L2(P)
    M = np.linalg.qr(np.column_stack([np.sqrt(P), np.eye(len(P))]))[0]
    phi = M[:, 1:n + 1] / np.sqrt(P)[:, None]
    lam, V = np.linalg.eigh(C0 - np.outer(mu, mu))
    B = mu + phi @ (V * np.sqrt(np.maximum(lam, 0))).T
    for x, b in zip(wells, B):
        w = x['w']; x['b'] = b
        h = lambda c: 0.25 * c
        def I(c, f):
            y = c + h(c) * X
            return np.sum(h(c) * WT * f(w * y) * (1 - X**2)**4)
        r = lambda c: I(c, F) / I(c, lambda e: -dF(e)) - Teff(w)
        estar = pw * (Teff(w) - T0) / w
        c = brentq(r, estar / 2, estar * 2, xtol=1e-15)
        x.update(c=c, h=h(c), N=1 / np.sqrt(I(c, F) * np.pi / Z))
    return wells, F, Z


def classical(wells, F, Z, times, n):
    """Averages over phase space with explicit Poisson brackets on a (J, theta) grid.
    F' is never used here, so agreement tests the integration by parts too."""
    out = []
    for t in times:
        C, B = np.zeros((n, n)), np.zeros((n, n))
        for x in wells:
            J = x['c'] + x['h'] * X
            g = x['N'] * (1 - X**2)**2
            dg = x['N'] * 2 * (1 - X**2) * (-2 * X) / x['h']
            rho = (F(x['w'] * J) / Z * x['h'] * WT)[:, None] * (2 * np.pi / len(TH))
            def obs(s):
                e = np.exp(1j * (TH + x['w'] * s))[None, :, None] * x['v'][None, None]
                return (e * g[:, None, None]).real, (e * dg[:, None, None]).real, (1j * e * g[:, None, None]).real
            a, aJ, ath = obs(t); b, bJ, bth = obs(0.)
            C += np.einsum('jt,jti,jtk->ik', rho * np.ones(len(TH)), a, b)
            B += np.einsum('jt,jti,jtk->ik', rho * np.ones(len(TH)), ath, bJ) - \
                np.einsum('jt,jti,jtk->ik', rho * np.ones(len(TH)), aJ, bth)
        out.append((C, B))
    vol = np.array([1 / x['w'] for x in wells]); vol /= vol.sum()
    S = sum(q * np.outer(x['b'], x['b']) for q, x in zip(vol, wells))
    mean = sum(q * x['b'] for q, x in zip(vol, wells))
    return mean, [(C + S, B) for C, B in out]


def main():
    rng = np.random.default_rng(3)
    times = np.linspace(0, 9, 13)
    worst = 0
    for E, beta in ((np.array([0, 1., 2.7]), .7), (np.array([0, .6, 1.9, 3.1]), 2.), (np.array([0, 1., 2.7]), np.inf),
                    (np.array([0., 0., 1.3]), 1.1)):
        d = len(E)
        A = []
        for _ in range(2):
            m = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            A.append((m + m.conj().T) / 2)
        p, q = quantum(E, beta, A, times)
        wells, F, Z = build(E, beta, A)
        mean, c = classical(wells, F, Z, times, 2)
        e = max([abs(mean - [np.sum(p * np.diag(a).real) for a in A]).max()] +
                [abs(x - y).max() for s, t in zip(q, c) for x, y in zip(s, t)])
        worst = max(worst, e)
        print(f'  levels {E}, beta={beta}: {len(wells)} wells, largest mismatch {e:.1e}')
    assert worst < 1e-9
    # what a real classical Gibbs state must do instead
    w = np.array([.5, 1., 2.])
    print('  effective temperature w/2 coth(w/2T) at T=1:', np.round(w / 2 / np.tanh(w / 2), 4), '; a classical Gibbs state gives 1 at all three')
    print('  at T=0:', w / 2, '; a classical Gibbs state gives one number for all three')


if __name__ == '__main__':
    main()
