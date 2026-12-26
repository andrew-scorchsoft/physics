"""Checks for the doubled squeezed-state cell. Run with Python, NumPy and SciPy.

All energies are in units of the parent gap Delta. t = tanh(r). The twist is
uniform, so identical on-site ground states also minimise every swap bond.
The CSV ground-energy bounds use integer arithmetic at rational trial energies.
Mode sums, pole estimates and finite-dimensional controls use floating point.
No observational data or cosmological fits enter these tests.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

# theta/pi and the corresponding EXACT 2 cos(2 theta). This makes all
# quadratic forms in the resolvent rational, even at theta = pi/6.
TWISTS = {"0": 2, "1/6": 1, "1/4": 0, "1/3": -1, "1/2": -2}
GRID = 10**15
PRECISION = 10**26
EPS = F(1, 100)


def check(test, reason):
    if not test:
        raise ArithmeticError(reason)


def tail(t, n):
    """Probability of total pair number N > n in the untruncated state."""
    x = t*t
    return x**(n+1) * (1 + (n+1)*(1-x))


def cutoff(t):
    n = 0
    while tail(t, n) > F(1, 10**20):
        n += 1
    return n


def resolvent_bounds(t, eps, eta, twist, nmax, tick):
    """Rigorous bounds on <G|(1 + eps Q + eta W - tick/GRID)^-1|G>.

    In sector N, the N+1 equal-amplitude components have successive phase
    differences 2 theta. Q is the path Laplacian and W is 1/2 at the two
    endpoints, except at N=0 where Q=0 and W=1. Scale the tridiagonal by
    GRID. Its leading minors d[j] before the last endpoint do not depend on
    N. For j<=k the inverse entry of the scaled matrix is
    b^(k-j) d[j] d[N-k]/det, by the tridiagonal cofactor formula.
    Floor each nonnegative contribution separately on a fine integer grid.
    """
    check(0 <= tick < GRID, "trial energy above parent gap")
    check((GRID*eps).denominator == (GRID*eta/2).denominator == 1,
          "couplings must be exact on the selected grid")
    a, b, w = GRID-tick, int(GRID*eps), int(GRID*eta/2)
    edge = a + b + w
    d = [1, edge]
    for j in range(2, nmax+1):
        d.append((a+2*b)*d[-1] - b*b*d[-2])
    conv = [sum(d[j]*d[n-j] for j in range(n+1)) for n in range(nmax+1)]
    # phase[l] = 2 b^l cos(2 l theta)
    c = TWISTS[twist]
    phase = [2, b*c]
    for j in range(2, nmax+1):
        phase.append(b*c*phase[-1] - b*b*phase[-2])
    p, q = (t*t).as_integer_ratio()
    num, den = (q-p)**2, q*q
    lower = 0
    for n in range(nmax+1):
        determinant = edge*d[n] - b*b*d[n-1] if n else a+2*w
        quadratic = conv[n] + sum(phase[j]*conv[n-j] for j in range(1, n+1))
        check(determinant > 0 and quadratic > 0, "resolvent positivity")
        lower += (PRECISION * GRID * num * quadratic) // (den * determinant)
        num *= p
        den *= q
    omitted = tail(t, nmax)
    # 0 <= eps Q + eta W <= (4 eps + eta) I, including in the omitted tail.
    lo = F(lower, PRECISION) + omitted * F(GRID, a+4*b+2*w)
    hi = F(lower+nmax+1, PRECISION) + omitted * F(GRID, a)
    return lo, hi


def certified_energy(t, eps, eta, twist, nmax, estimate):
    """Enclose the unique subgap root of the increasing resolvent minus 1.

    The numerical estimate is only a starting point. The sign certificates
    do not rely on floating-point arithmetic. At zero use operator positivity.
    """
    if twist == "0" and eta == 0:
        return 0, 0  # the uniform vector in every path sector is in ker Q
    mid = round(estimate*GRID)
    width = 2
    while width < GRID // 10:
        lo, hi = max(0, mid-width), mid+width
        if ((lo == 0 or resolvent_bounds(t, eps, eta, twist, nmax, lo)[1] <= 1)
                and resolvent_bounds(t, eps, eta, twist, nmax, hi)[0] >= 1):
            return lo, hi
        width *= 2
    raise ArithmeticError("failed to bracket the infinite-dimensional energy")


@lru_cache(maxsize=12)
def sectors(t, eps, eta, nmax):
    """Independent numerical path eigenvectors; include every N through nmax."""
    values, vectors = [], []
    for n in range(nmax+1):
        if n == 0:
            energy, basis = np.array([float(eta)]), np.ones((1, 1))
        else:
            diag = np.full(n+1, 2*float(eps))
            diag[[0, -1]] = float(eps+eta/2)
            energy, basis = eigh_tridiagonal(diag, np.full(n, -float(eps)))
        values.append(energy)
        vectors.append((1-float(t)**2)*float(t)**n*basis.T)
    return np.concatenate(values), vectors


def weights(vectors, theta, derivative=False):
    parts = []
    for n, basis in enumerate(vectors):
        j = np.arange(-n, n+1, 2)
        ket = j if derivative else np.exp(1j*theta*j)
        parts.append(abs(basis @ ket)**2)
    return np.concatenate(parts)


def energy(t, eps, eta, twist, nmax):
    ev, bases = sectors(t, eps, eta, nmax)
    prob = weights(bases, np.pi*float(F(twist)))
    np.testing.assert_allclose(prob.sum(), float(1-tail(t, nmax)), atol=2e-14, rtol=0)
    # Algebraically equivalent to the secular equation on normalised retained
    # sectors, with reduced cancellation for energies close to zero.
    def residual(x):
        return np.sum(prob * ((x-ev)/(1+ev-x)))
    estimate = brentq(residual, -1e-10, float(4*eps+eta)+1e-10, xtol=1e-16)
    lo, hi = certified_energy(t, eps, eta, twist, nmax, estimate)
    check(hi-lo <= 32, "certificate too broad")
    check(lo/GRID-5e-15 <= estimate <= hi/GRID+5e-15, "eigensolver disagrees")
    s2 = F(2-TWISTS[twist], 4)
    # The lower bound follows from monotonicity in eta and the unlifted
    # rank-one secular equation. The upper bound uses G as a trial state.
    lower = 4*eps*t*t*s2/(1+4*eps)
    upper = 4*eps*t*t*s2 + eta*(1-t*t)
    check(F(hi, GRID) >= lower and F(lo, GRID) <= upper, "variational bounds")
    return lo, hi


def response(t, eps, nmax):
    """Uniform radial/angle response at eta=theta=0, zero bare inertia.

    Site energies E=1+eps*lambda in each one-defect channel. The real kernel
    sum p[E/(E^2-omega^2) - 1] has constant -C and slope A in omega^2.
    Stiffness is 2C. Estimate the pole both with C/A and without expanding
    the frequency denominator. The exact pole below is numerical in cutoff.
    """
    ev, bases = sectors(t, eps, F(0), nmax)
    p = weights(bases, 0., derivative=True)
    g = 2*float(t*t/(1-t*t)**2)
    np.testing.assert_allclose(p.sum(), g, atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(np.sum(p*ev), float(4*eps*t*t), atol=1e-13)
    E = 1+ev
    C, A, S = np.sum(p*ev/E), np.sum(p/E**3), np.sum(p/E**2)
    def kernel(w2, shift=0.):
        return np.sum(p*((w2-(E+shift)*(ev+shift))/((E+shift)**2-w2)))
    pole = brentq(kernel, 0., .5, xtol=1e-16)
    leading = float(2*eps*(1-t*t)**2)
    h = 1e-6
    slopes = [(kernel(h)-kernel(-h))/(2*h), (kernel(0,-h)-kernel(0,h))/(2*h)]
    np.testing.assert_allclose(slopes, [A,S], rtol=5e-9)
    check(1/(1+4*float(eps))-1e-12 <= C/float(4*eps*t*t) <= 1+1e-12,
          "static response bound")
    check(0 < pole <= C/A < 1.2*leading, "pole or low-frequency approximation")
    # The second derivative of the frozen ground energy must give 2C.
    prob = weights(bases, 1e-4)
    e = brentq(lambda x: np.sum(prob*((x-ev)/(1+ev-x))), -1e-9, .5, xtol=1e-19)
    np.testing.assert_allclose(e/1e-8, C, rtol=5e-6)
    # d_r G is constant inside every path sector, hence is a zero mode of Q.
    u = float(t)
    pr = np.concatenate([abs(basis @ np.full(n+1,n*(1-u*u)/u-2*u))**2
                         for n,basis in enumerate(bases)])
    np.testing.assert_allclose([pr.sum(), np.sum(pr*ev)], [2.,0.], atol=2e-12)
    # Example lattice mode with J/Delta=0.3, ka=(0.08,0,0).
    shift = .3*4*np.sin(.08/2)**2
    radial = brentq(lambda w: np.sum(pr*((E+shift)/((E+shift)**2-w)-1)), 0., .5)
    np.testing.assert_allclose(radial, shift*(1+shift), atol=1e-12)
    return [g, 2*C, A/g, S/g, leading, C/A, pole, radial]


def controls():
    """Direct finite Fock matrices, a sharp product bound, and overlap metric."""
    # Local on the lattice, but the permutation mixes the two arms.
    d = 3
    T = np.zeros((d*d,d*d))
    V = np.eye(d*d)
    for n in range(1,d):
        T[(n-1)*(d+1), n*(d+1)] = 1.
        i, j = n*(d+1), n*d
        V[[i,j]] = V[[j,i]]
    L = np.kron(T,np.eye(d*d))-np.kron(np.eye(d*d),T)
    Q = L.T @ L
    P = T.T @ T
    W = np.eye(d**4)-.5*(np.kron(P,np.eye(d*d))+np.kron(np.eye(d*d),P))
    V2 = np.kron(V,V)
    def doubled(z):
        psi = np.diag(z**np.arange(d)).ravel()
        psi /= np.linalg.norm(psi)
        return np.kron(psi,psi.conj())
    x, y = doubled(.6), doubled(.5j)
    np.testing.assert_allclose(np.vdot(x,y), np.vdot(V2@x,V2@y))
    for psi in (x,y):
        ctrl = V2@psi
        np.testing.assert_allclose(Q@ctrl, 0.)
        np.testing.assert_allclose(W@ctrl, ctrl)
        # Same physical perturbation on the separable arm state.
        H = np.eye(d**4)-np.outer(ctrl,ctrl.conj())+.01*Q+.0025*W
        np.testing.assert_allclose(np.linalg.eigvalsh(H)[0], .0025, atol=2e-14)
    # A and B each put equal amplitude on (1,0) and (0,1). In the storage
    # order A+, B+, A-, B- the central two paired states saturate the bound.
    arm = np.zeros((d,d))
    arm[0,1] = arm[1,0] = 1/np.sqrt(2)
    product = np.einsum("ac,bd->abcd",arm,arm).ravel()
    C = np.kron(T.T,T)
    np.testing.assert_allclose(product@C@product, .25)
    # Infinite analytic pair overlap vs. an independently summed cutoff.
    t = .6
    r = np.arctanh(t)
    for dr,da in [(1.,0.),(0.,1.),(1.,1.)]:
        h = 1e-4
        z = np.tanh(r+h*dr)*np.exp(1j*h*da)
        overlap = np.sqrt((1-t*t)*(1-abs(z)**2))/(1-t*z)
        seq = np.sqrt((1-t*t)*(1-abs(z)**2))*np.sum((t*z)**np.arange(90))
        np.testing.assert_allclose(seq,overlap,atol=1e-14)
        np.testing.assert_allclose((1-abs(overlap)**4)/h**2,
                                   2*(dr**2+(t*da/(1-t*t))**2),rtol=3e-4)
    # A small-sector consistency check on the integer inverse and tail.
    for twist in TWISTS:
        t0,eta = F(3,5),F(1,400)
        theta = np.pi*float(F(twist))
        ev, bases = sectors(t0, EPS, eta, 6)
        prob = weights(bases, theta)
        lo,hi = resolvent_bounds(t0,EPS,eta,twist,6,GRID//100)
        actual = np.sum(prob/(.99+ev)) + float(tail(t0,6))/(.99+.02)
        check(float(lo) < actual < float(hi), "short-tail consistency")


def swap_control():
    """Check the response against a full two-cell Hamiltonian, without a
    one-defect projection. N<=1 per cell preserves the path Laplacian,
    but changes the metric, so no continuum numbers use this truncation.
    """
    t, eps, coupling = .6, .01, .3
    # Local basis vacuum, + pair, - pair. The antisymmetric eigenstate has
    # Q eigenvalue 2. Its symmetric complement has eigenvalue 0.
    q = np.array([[0.,0.,0.],[0.,1.,-1.],[0.,-1.,1.]])
    g = np.array([1., t, t])/np.sqrt(1+2*t*t)
    h = np.eye(3) - np.outer(g,g) + eps*q
    swap = np.eye(9).reshape(3,3,3,3).transpose(0,1,3,2).reshape(9,9)
    pair = (np.kron(h,np.eye(3)) + np.kron(np.eye(3),h)
            + coupling*(np.eye(9)-swap))
    energies, eigen = np.linalg.eigh(pair)
    np.testing.assert_allclose(energies[0], 0., atol=2e-15)
    ground = np.kron(g,g)
    np.testing.assert_allclose(abs(ground @ eigen[:,0]), 1.)
    for tangent, qval in [(1j*np.array([0.,g[1],-g[2]]), 2.),
                           (np.array([-2*t,1.,1.]), 0.)]:
        dh = -np.outer(tangent,g) - np.outer(g,tangent.conj())
        norm = np.vdot(tangent,tangent).real
        for sign in (1, -1):
            force = (np.kron(dh,np.eye(3))+sign*np.kron(np.eye(3),dh))/np.sqrt(2)
            prob = abs(eigen[:,1:].T @ force @ ground)**2
            target = 1 + eps*qval + coupling*(1-sign)
            for w in (0., .08, .23):
                response_full = np.sum(prob*energies[1:]/(energies[1:]**2-w*w))-norm
                projected = norm*(target/(target**2-w*w)-1)
                np.testing.assert_allclose(response_full, projected, atol=2e-14)


def decimal(tick):
    sign = "-" if tick < 0 else ""
    units, frac = divmod(abs(tick), GRID)
    return f"{sign}{units}.{frac:015d}"


def main():
    controls()
    swap_control()
    rows = []
    cases = [(F(3,5),F(0)), (F(3,5),F(1,400)), (F(3,5),F(1,100)),
             (F(1,4),F(0)), (F(1,2),F(0)), (F(4,5),F(0))]
    for t,eta in cases:
        nmax = cutoff(t)
        zero = energy(t,EPS,eta,"0",nmax)
        modes = response(t,EPS,nmax) if not eta else []
        for twist in (TWISTS if t == F(3,5) and not eta else ["0","1/2"]):
            lo,hi = energy(t,EPS,eta,twist,nmax)
            dl,dh = (lo-zero[1],hi-zero[0]) if twist != "0" else (0,0)
            verdict = ""
            if twist == "1/2":
                threshold = EPS * GRID
                verdict = "yes" if dl>threshold else ("no" if dh<=threshold else "unresolved")
                check(F(dh,GRID) >= 4*EPS*t*t/(1+4*EPS) - eta*(1-t*t),
                      "finite twist lower bound")
                print(f"t={float(t):.2f} eta={float(eta):.4f} N={nmax:3}  "
                      f"twist/eps=[{dl/float(threshold):.13f}, {dh/float(threshold):.13f}]  "
                      f"exceeds separable ceiling: {verdict}")
                if modes:
                    print(f"  e''={modes[1]:.12g}, omega^2/Delta^2={modes[6]:.12g}")
            row_modes = [f"{x:.15g}" for x in modes] if twist=="0" and modes else [""]*8
            rows.append([float(t), float(EPS), float(eta), twist, nmax,
                         f"{float(tail(t,nmax)):.9e}", decimal(lo), decimal(hi),
                         decimal(dl), decimal(dh), verdict, 0, *row_modes])
    headings = ["t","epsilon_over_Delta","eta_over_Delta","theta_over_pi","Nmax",
                "tail_probability_approx","e_lower","e_upper","e_minus_e0_lower",
                "e_minus_e0_upper","exceeds_separable_at_half_pi","control_e_minus_e0",
                "g_theta_theta_doubled","e_second_theta","time_ratio","space_ratio",
                "mass2_leading","mass2_two_derivative","omega2_uniform_pole",
                "omega2_radial_J0.3_ka0.08"]
    with Path(__file__).with_suffix(".csv").open("w",newline="",encoding="utf-8") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(headings)
        writer.writerows(rows)
    print("All checks passed. Empty response columns are outside eta=theta=0.")


if __name__ == "__main__":
    main()
