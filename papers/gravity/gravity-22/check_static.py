"""Numerical cross-check of the limiting static response in Gravity 22.

For t=Q mu/g and c=1+t, model the auxiliary target only. Collapse the short
prefix to a jump from P=2c, u=0 to P=2c(1+k), u=k. This contributes
-2ck Y(0)^2 to the form and k Y(0) to the linear functional. With s=-log x
the jump is at large s. The truncations s=50 (profile) and s=38 (shooting)
stand in for infinity. This is a check of the asymptotic, not a construction
of a global law, a finite-k full boundary shot or a verified error bound.

Use the original unsquared form. Normalising the response as y=k Z_s with
flux F=4 n G^2 dot y gives y_s=-F/(4 n G^2), F_s=k dot(G^2)-(-dot P/k)y.
Regularity requires F(0)=0 at s=0. The prefix jump requires F+2cy=-k at
large s. The limiting formula is used only to compare the final numbers.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline


def response(k, lam, steps, t=1.):
    """Return the scaled response, horizon kGZ_s and trial energy over k²."""
    c = 1 + t
    S0 = 4*c/(3*t) - 2
    s = np.linspace(0., 50., steps + 1)
    x = np.exp(-s)

    def primitive(q):
        return make_interp_spline(s, q, k=5).antiderivative()(s)

    def integral(q):
        return primitive(q)[-1]

    G = np.ones_like(x)
    mean = 0.
    for _ in range(12):
        phase = np.sqrt(k) * primitive(G)
        S = S0 + lam*np.sqrt(k)*(np.sin(phase) - mean)
        H = G*(G + S)
        J = np.exp(k * primitive(H))
        J /= integral(J*x)
        A = t*x*J
        C = 1 + primitive(A)
        I = primitive((2 + S)*A)/8
        r = x**3 * np.exp(k*primitive(G*G))
        n = primitive(r*C)/r
        G_new = np.empty_like(G)
        G_new[1:] = 1 + I[1:]/n[1:]
        G_new[0] = 1 + (2 + S[0])*A[0]/8
        mean_new = integral(x*J*np.sin(phase))
        error = max(abs(mean_new-mean), np.max(abs(G_new-G)))
        G, mean = G_new, mean_new
        if error < 1e-14:
            break
    assert error < 1e-11

    u = k*G**2
    ndG = (3-u)*I + C*(G-1) - (2+S)*A/8
    dG = np.empty_like(G)
    dG[1:] = ndG[1:]/n[1:]
    # Differentiate the equation for n dot G at the horizon.
    dG[0] = ((G[0]-1)*(4-u[0]+A[0]-k*H[0])-lam*k*G[0]*A[0]/8)/2
    a = 2*((G*G+H)*A - 2*C*G*dG)  # -dot P / k
    b = 2*G*dG                     # dot(G^2)
    c3 = np.empty_like(G)
    c3[0] = 1/(4*G[0]**2)
    c3[1:] = s[1:]/(4*n[1:]*G[1:]**2)
    coeff = make_interp_spline(s, np.column_stack((a,b,c3)), k=5)

    def shoot(s_val, state):
        # Homogeneous solution and a particular solution, with their pairings.
        y, f, _, z, g, _ = state
        a_t, b_t, c_t = coeff(s_val)
        df = -a_t*y
        dg = b_t - a_t*z
        return (-c_t*(f/s_val if s_val else df), df, b_t*y,
                -c_t*(g/s_val if s_val else dg), dg, b_t*z)

    sol = solve_ivp(shoot, (0.,38.), (1.,0.,0.,0.,0.,0.), method="DOP853",
                    atol=5e-14, rtol=5e-14, max_step=0.06)
    assert sol.success
    y,f,i,z,g,j = sol.y[:,-1]
    # Actual solution is horizon_value * homogeneous + k * particular.
    horizon_value = -k*(2*c*z+g+1)/(2*c*y+f)
    explicit = t - k*(integral(H*A)+G[0]**2)/2
    result = explicit - horizon_value*(y+i) - k*(z+j)

    # Separate direct quadrature for the trial Y=1/G in the original form.
    test_energy = (integral((4*n*dG**2+a)/G**2)-2*c)/k
    return result, horizon_value*G[0], test_energy


if __name__ == "__main__":
    for t in (0.5, 1., 3.):
        c = 1 + t
        lam_star = 8*c*(4+t)/(9*t**2*(2+t))
        lam = 1.01*lam_star
        M = 2*c*(4+t)/(9*t) + t*lam/2
        limit = t - (4+t)**2/(9*M)
        print(f"t={t:g}  Lambda={lam:.9f}  threshold={t**2/(2*c):.9f}")
        print(f"limits  d={limit:.9f}  kGZ={(4+t)/(3*M):.9f}  E/k²={M:.9f}")
        for k, steps in ((1e-5, 20000), (1e-6, 10000), (1e-6, 20000)):
            D, V, E = response(k, lam, steps, t)
            print(f"k={k:g}  grid={steps}  d={D:.9f}  kGZ={V:.9f}  E/k²={E:.9f}")
            # Regression tolerance for these runs only, not an error estimate.
            np.testing.assert_allclose((D, V, E), (limit, (4+t)/(3*M), M),
                                       rtol=1e-4, atol=0.)

    # Test the signed extension and both sides of the thermodynamic threshold.
    print("Prescribed limiting responses at t=1")
    for d in (-1., .25, 1/3, .9):
        M = 25/(9*(1-d))
        lam = 2*(M - 20/9)
        D, V, E = response(1e-6, lam, 20000)
        print(f"limit={d:.9f}  Lambda={lam:.9f}  d={D:.9f}  kGZ={V:.9f}  E/k²={E:.9f}")
        np.testing.assert_allclose((D, V, E), (d, 5/(3*M), M), rtol=1e-4, atol=0.)
