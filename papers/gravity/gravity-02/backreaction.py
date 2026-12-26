"""Exact nonlinear plane-symmetric AdS4 initial data, in units z_ref=1.

Run with Python 3, NumPy and SciPy. Rewrites only backreaction.csv.
The profile fixes canonical data (h, Pi), with Pi=e^delta h_t/F. The comparison
to free waves holds these data fixed, not h_t or a boundary stress history.
We set A=16 pi G_4/L^2=1 as in energy.py. Energy per area equals 2 m_0/A.
All numbers here are dimensionless using the specified reference length.
No statements are made about future horizons, stability or quantum corrections.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import exp1

A = 1.
U_MAX = 60.
AMPLITUDES = (.001, .01, .1, .3, 1., 3., 10., 30.)


def close(x, y, tol=5e-12):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def integrate(fun, start=0., stop=np.inf):
    return quad(fun, start, stop, epsrel=2.e-13, epsabs=2.e-14, limit=250)[0]


def canonical(z, a):
    """h=0, Pi=2 lambda z^(-5/2) exp[-1/(2 z^3)], lambda^2=3a."""
    return 2*np.sqrt(3*a)*z**(-2.5)*np.exp(-.5/z**3)


def Q(z, a):
    return canonical(z,a)**2/(4*z*z)


def lapse(u, a):
    """delta, with u=1/z^3. The actual lapse includes F and L/z."""
    return a*np.exp(-u)


def mass_boundary(a):
    # Ein(a) = integral_0^a (1-exp(-x)) dx/x.
    return np.euler_gamma + np.log(a) + exp1(a)


def blackening(u, a):
    """F = 1-m/u from the integrating factor for (u-m)' + delta (u-m)=1."""
    if u == 0.:
        return 1.
    d = lapse(u,a)
    if u < .01:
        # Avoid subtraction of almost equal exponential integrals.
        return integrate(lambda x: np.exp(d-lapse(x*u,a)),0.,1.)
    return np.exp(d)*(exp1(d)-exp1(a))/u


def tangent_check(a):
    """Directional derivative of the nonlinear mass Hamiltonian.

    Vary Pi -> Pi[1+s(1-exp(-u))]. Reintegrating the lapse gives
    d_s=a y[(1+s)^2-s(1+s)y+s^2 y^2/3] with y=exp(-u).
    Compare complex-step differentiation to Dm0 = int exp(-delta) F DQ dz.
    """
    step = 1.e-20
    s = 1j*step
    def derivative(u):
        y = np.exp(-u)
        ds = a*y*((1+s)**2-s*(1+s)*y+s*s*y*y/3)
        return (a*u*y*(1+s*(1-y))**2*np.exp(-ds)).imag/step
    def generated(u):
        d = lapse(u,a)
        return 2*u*d*(1-np.exp(-u))*np.exp(-d)*blackening(u,a)
    vals = [integrate(fn,0.,U_MAX) for fn in (derivative,generated)]
    close(*vals)
    return abs(vals[0]-vals[1])


def run(a):
    # Independent quadrature directly in z, initially h_z=0. Boundary z=0,
    # interior z=infinity. Integrating delta_z=z^3 Q gives delta=a exp(-1/z^3).
    m_free = integrate(lambda z: Q(z,a))
    delta_interior = integrate(lambda z: z**3*Q(z,a))
    m_red = integrate(lambda z: np.exp(-lapse(z**-3,a))*Q(z,a))
    m0 = mass_boundary(a)
    close(m_free,a)
    close(delta_interior,a)
    close(m_red,m0)
    close(m0,integrate(lambda x: -np.expm1(-x)/x,0.,a))

    # Integrate the original mass constraint from the deep interior u=0.
    # m_u = delta (u-m), m(0 in u)=0. The Cauchy condition m(infinite z)=0
    # removes any independent background mass. F is strictly positive here.
    sol = solve_ivp(lambda u,m: lapse(u,a)*(u-m), (0.,U_MAX), [0.],
                    method="DOP853", rtol=1e-13, atol=1e-15,
                    max_step=.18, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    u = np.unique(np.r_[np.geomspace(1e-5,1.,55), np.linspace(1.,U_MAX,240)])
    m = sol.sol(u)[0]
    f = 1-m/u
    f_closed = np.array([blackening(x,a) for x in u])
    close(f,f_closed)
    close(m,u*(1-f_closed))
    close(m[-1],m0)
    # For the unresolved interval u>U_MAX, 0<=m_u<=a u exp(-u).
    tail_bound = a*(1+U_MAX)*np.exp(-U_MAX)
    if np.any(np.diff(m) < -2.e-12) or np.any(m < 0.):
        raise ArithmeticError("mass must increase towards the boundary")

    # F_u = (1-F)/u - delta F. The minimum occurs at u>1, where the
    # decreasing F meets the increasing nullcline 1/(1+u delta).
    u_min = brentq(lambda x: blackening(x,a)-1/(1+x*lapse(x,a)),1.,U_MAX)
    f_min = blackening(u_min,a)
    lower = 1/(1+a/np.e)
    close(f_min,1-sol.sol(u_min)[0]/u_min)
    if not (0 < lower <= f_min <= min(f)+5e-12 and max(f) <= 1+5e-12):
        raise ArithmeticError("initial-slice blackening bound failed")
    if not np.exp(-a) <= m0/a < 1.:
        raise ArithmeticError("redshift must reduce the free mass")
    # Taylor's theorem bounds the first omitted term after a - a^2/4.
    if not -5.e-14 <= m0-a+a*a/4 <= a**3/18+5.e-14:
        raise ArithmeticError("weak-field correction failed")
    variation_error = tangent_check(a)
    return [a,np.sqrt(3*a),m_free,m0,2*m_free/A,2*m0/A,m0/a,
            100*(1-m0/a),f_min,u_min**(-1/3),lower,abs(m_red-m0),
            abs(m[-1]-m0),max(abs(f-f_closed)),variation_error,tail_bound]


def main():
    rows = [run(a) for a in AMPLITUDES]
    headings = ["a","lambda","m_free","m_boundary","energy_free","energy_boundary",
                "fraction","reduction_percent","F_min","z_at_F_min","F_lower_bound",
                "mass_quadrature_error","mass_ode_error","max_F_error",
                "mass_variation_error","mass_tail_bound"]
    with Path(__file__).with_suffix(".csv").open("w",newline="",encoding="utf-8") as fp:
        writer = csv.writer(fp,lineterminator="\n")
        writer.writerow(headings)
        writer.writerows([[f"{x:.14g}" for x in row] for row in rows])
    print("     a          m(0)       energy/free        min F")
    for row in rows:
        print(f"{row[0]:6g}   {row[3]:13.10f}    {row[6]:12.10f}    {row[8]:12.10f}")
    print("Max errors: mass quadrature, mass ODE, F, Hamiltonian variation")
    print(np.max(np.asarray(rows)[:,11:15],axis=0))
    print("All initial-slice tests passed.")


if __name__ == "__main__":
    main()
