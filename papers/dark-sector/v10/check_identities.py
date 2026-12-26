"""Independent matrix and quadrature checks of the examples in the paper."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, expm


def relative_entropy(rho, sigma):
    # Evaluate both traces in eigenbases; faithful test states keep the logs finite.
    p, v = eigh(rho, driver="ev")
    q, w = eigh(sigma, driver="ev")
    if min(min(p), min(q)) <= 0:
        raise ValueError("This numerical check assumes faithful states.")
    overlap = abs(v.conj().T @ w)**2
    return p @ np.log(p) - p @ overlap @ np.log(q)


def check_state_metrics():
    s = .61
    pz = np.diag([1., -1.])
    px = np.array([[0., 1.], [1., 0.]])
    rho = (np.eye(2) + s*pz)/2
    angle = .72
    sigma = (np.eye(2) + s*(np.cos(angle)*pz + np.sin(angle)*px))/2
    np.testing.assert_allclose(relative_entropy(rho, sigma),
                               s*np.arctanh(s)*(1-np.cos(angle)), rtol=1e-12)
    b, alpha, gamma = .62, .23 + .09j, -.14 + .19j
    errors = []
    for dim in (18, 32):
        a = np.diag(np.sqrt(np.arange(1, dim)), 1)
        thermal = np.exp(-b*np.arange(dim))
        thermal /= sum(thermal)
        def state(z):
            unitary = expm(z*a.T - np.conj(z)*a)
            return (unitary*thermal) @ unitary.conj().T
        errors.append(abs(relative_entropy(state(alpha), state(gamma)) -
                          b*abs(alpha-gamma)**2))
    print("Qubit identity passed. Truncated oscillator errors at d=18,32:", errors)
    assert errors[1] < 2e-7 and errors[1] < errors[0]/100


def check_interval_test():
    u, c = .5, .2
    b = .75/(3+c-u**2)
    def y(n):
        return (1-b)*np.exp(-u*u*n) + b*np.exp(-(3+c)*n)
    def estimate(za, zb):
        na, nb = -np.log1p(za), -np.log1p(zb)
        s = -np.log(y(nb)/y(na)) - quad(lambda n: .75*np.exp(-(3+c)*n)/y(n), na, nb)[0]
        t = quad(lambda n: (c*np.exp(c*n))**2, na, nb)[0]
        # Raychaudhuri also fixes E=u² at every epoch.
        np.testing.assert_allclose(s, u*u*(nb-na), rtol=1e-12)
        return s/t
    intervals = [estimate(1, .4), estimate(.4, 0)]
    print("Inferred C for two successive intervals:", intervals)
    np.testing.assert_allclose(intervals, [7.673, 6.680], atol=.001)


if __name__ == "__main__":
    check_state_metrics()
    check_interval_test()
