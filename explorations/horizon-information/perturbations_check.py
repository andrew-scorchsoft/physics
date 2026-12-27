"""Check the two radiative master systems in perturbations.md."""
from math import sqrt, sinh, cosh, acosh
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp
from matter_check import vacuum


def potentials():
    n, f, a, z, s = sp.symbols("n f a z s", positive=True)
    m = n-2
    J = 2*n-z-4*f + 2*f*(m+a)/z
    S = sp.Matrix([[m*J/z, -sp.sqrt(m*a)*(J+2*f*s)/z],
                   [-sp.sqrt(m*a)*(J+2*f*s)/z, n*s+a*(J+4*f*s)/z]])
    # Compare r^2 S with NYS 3.83-85 in variables L=(n-2)/2,
    # a=16 pi q^2 L_F/r^2, u=2 F L_FF/L_F.
    L, u = m/2, s-1
    S11 = -2*L+8*L*(L-f+1)/z+8*f*L**2/z**2+4*f*L*a/z**2
    S12 = sp.sqrt(2*L*a)*(-2*f*a/z**2-2*f*u/z + 1-2*(2*L-f+2)/z-4*f*L/z**2)
    S22 = n-a + 4*a*(L+1+f*L/z+f*u)/z+n*u+2*f*a**2/z**2
    for ours, expanded in zip((S[0,0], S[0,1], S[1,1]), (S11,S12,S22)):
        assert sp.factor(ours-expanded) == 0
    # Independent determinant form, NYS 4.4.
    det = 8*L*f*a*s*(L+1-f*s)/z**2 + 4*L*(L+1)*s*((-z-4*f+4*L+4)*z+4*L*f)/z**2
    assert sp.factor(S.det()-det) == 0
    assert sp.factor(S22.subs(n, 2)-(2*s-a+4*a*(1+f*(s-1))/z+2*f*a*a/z**2)) == 0
    print("type II potential, external determinant and dipole continuation: OK")


def matrix(r, alpha, ell, sector, k):
    """M on the unblended region. Logarithmic derivatives implement D shifts."""
    Q = 1-alpha**2
    b = 0.5*sqrt(Q)
    n = ell*(ell+1)
    m = n-2
    f, fp = alpha**2-(b-r)**2, 2*(b-r)
    g = 1.25-r/sqrt(Q)
    a = 2*Q*g
    kap, nu = r/(2*sqrt(Q)*g), g*r*r/(k*Q)
    z = r*fp-2*f+n
    J = 2*n-z-4*f+2*f*(m+a)/z
    if sector == 1:
        S = np.array([[m, sqrt(m*a)], [sqrt(m*a), n*nu**2+a]])
    else:
        cross = -sqrt(m*a)*(J+2*f*kap)/z
        S = np.array([[m*J/z, cross], [cross, n*kap+a*(J+4*f*kap)/z]])
    # D_II proportional to (r,r sqrt(g)), D_I proportional to reciprocals.
    dlog = np.array([1/r, 1/r-1/(2*sqrt(Q)*g)])
    ddlog = np.array([-1/r**2, -1/r**2-1/(2*Q*g**2)])
    sign = -1 if sector == 1 else 1
    M = S/r**2+np.diag(f*(sign*ddlog+dlog**2)+sign*fp*dlog)
    return M[1:,1:] if ell == 1 else M


def margins(k):
    for sector in (1, 2):
        v = (3/(16*k))**2 if sector == 1 else 1/3
        floor = 1e20
        for ell in (1,2,3,5,7,20,100,1000):
            n = ell*(ell+1)
            off = (3-2*sector)*sqrt(24*(n-2))
            target = np.array([[4*(n-2),off],[off,4*n*v+6]])
            if ell == 1:
                target = target[1:, 1:]
            assert np.allclose(matrix(0.5,0,ell,sector,k), target)
            for alpha in [0,1e-7,0.001,0.02]:
                b = 0.5*sqrt(1-alpha**2)
                for r in np.linspace(b-0.02, b+0.02, 101):
                    ev = np.linalg.eigvalsh(matrix(r,alpha,ell,sector,k))
                    floor = min(floor, (ev[0]-0.25)/n)
        assert floor > 0
        print(f"sector {sector}, sampled minimum shifted eigenvalue / n: {floor:.7f}")


def evolve(alpha, ell, sector, k, scaled):
    # In trapped coordinates r=b-alpha*cosh(s), y=alpha*t, use a Fourier mode
    # in y. Cross-check raw evolution with that of sqrt(sinh(s))*psi.
    b = 0.5*sqrt(1-alpha**2)
    p = 3.0
    r0, r1 = 1., acosh(0.02/alpha)
    d = min(2, ell)
    init = np.arange(1, d+1, dtype=float)
    def rhs(s, state):
        P, V = np.split(state, 2)
        M = matrix(b-alpha*cosh(s), alpha, ell, sector, k)
        acc = -(M@P) - (p/sinh(s))**2*P
        if scaled:
            acc += 0.25*(1-1/sinh(s)**2)*P
        else:
            acc -= cosh(s)/sinh(s)*V
        return np.r_[V, acc]
    V0 = -0.4*init
    data = np.r_[init,V0]
    if scaled:
        data = sqrt(sinh(r0))*np.r_[init,V0+0.5*cosh(r0)/sinh(r0)*init]
    sol = solve_ivp(rhs, (r0, r1), data, rtol=2e-10, atol=2e-12,
                    method="DOP853" if scaled else "RK45")
    assert sol.success
    P, V = np.split(sol.y[:, -1], 2)
    if scaled:
        V = (V-0.5*cosh(r1)/sinh(r1)*P)/sqrt(sinh(r1))
        P = P/sqrt(sinh(r1))
    return np.r_[P, V]*sqrt(sinh(r1))


if __name__ == "__main__":
    potentials()
    k = vacuum()
    margins(k)
    for alpha in (1e-3, 1e-6, 1e-10):
        error = 0.
        for ell in (1,2):
            for sector in (1,2):
                raw, rescaled = [evolve(alpha,ell,sector,k,u) for u in (False,True)]
                error = max(error, np.linalg.norm(raw-rescaled)/np.linalg.norm(rescaled))
                assert np.linalg.norm(rescaled) < 100
        assert error < 1e-6
        print(f"alpha={alpha:g}, maximum relative end-state difference={error:.3g}")
