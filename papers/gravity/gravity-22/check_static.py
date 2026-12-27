"""Numerical cross-check of the limiting static response in Gravity 22.

This models the auxiliary target only. Collapse the exponentially short prefix
to a jump from P=4, u=0 to P=4+4k, u=k. The jump contributes -4k Y(0)^2 to
the form and k Y(0) to the linear functional. In the code s=-log x, so the
jump is at large s. The upper truncations s=50 (profile) and s=38 (shooting)
stand in for infinity. This is a check of the asymptotic, not a construction
of a global law, a finite-k full boundary shot or a verified error bound.

Use the original unsquared form. Normalising the response as y=k Z_s with
flux F=4 n G^2 dot y gives y_s=-F/(4 n G^2), F_s=k dot(G^2)-(-dot P/k)y.
Regularity requires F(0)=0 at s=0. The prefix jump requires F+4y=-k at
large s. The limiting formula is used only to compare the final numbers.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline


def response(k, lam, steps):
    s = np.linspace(0., 50., steps + 1)
    x = np.exp(-s)

    def primitive(q):
        return make_interp_spline(s, q, k=5).antiderivative()(s)

    def integral(q):
        return primitive(q)[-1]

    G = np.ones_like(x)
    c = 0.
    for _ in range(12):
        phase = np.sqrt(k) * primitive(G)
        S = 2/3 + lam*np.sqrt(k)*(np.sin(phase) - c)
        H = G*(G + S)
        J = np.exp(k * primitive(H))
        J /= integral(J*x)
        A = x*J
        C = 1 + primitive(A)
        I = primitive((2 + S)*A)/8
        r = x**3 * np.exp(k*primitive(G*G))
        n = primitive(r*C)/r
        G_new = np.empty_like(G)
        G_new[1:] = 1 + I[1:]/n[1:]
        G_new[0] = 1 + (2 + S[0])*A[0]/8
        c_new = integral(A*np.sin(phase))
        error = max(abs(c_new-c), np.max(abs(G_new-G)))
        G, c = G_new, c_new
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

    def shoot(t, state):
        # Homogeneous solution and a particular solution, with their pairings.
        y, f, _, z, g, _ = state
        a_t, b_t, c_t = coeff(t)
        df = -a_t*y
        dg = b_t - a_t*z
        return (-c_t*(f/t if t else df), df, b_t*y,
                -c_t*(g/t if t else dg), dg, b_t*z)

    sol = solve_ivp(shoot, (0.,38.), (1.,0.,0.,0.,0.,0.), method="DOP853",
                    atol=5e-14, rtol=5e-14, max_step=0.06)
    assert sol.success
    y,f,i,z,g,j = sol.y[:,-1]
    # Actual solution is horizon_value * homogeneous + k * particular.
    horizon_value = -k*(4*z+g+1)/(4*y+f)
    explicit = 1 - k*(integral(H*A)+G[0]**2)/2
    result = explicit - horizon_value*(y+i) - k*(z+j)

    # Separate direct quadrature for the trial Y=1/G in the original form.
    test_energy = (integral((4*n*dG**2+a)/G**2)-4)/k
    return result, horizon_value*G[0], test_energy


if __name__ == "__main__":
    for lam in (16, 20):
        M = 20/9 + lam/2
        limit = 1 - 50/(40 + 9*lam)
        print(f"Lambda={lam}, limits D_Q={limit:.9f}, kGZ={5/(3*M):.9f}, E/k²={M:.9f}")
        for k in (1e-5, 1e-6):
            for steps in (10000, 20000):
                D, V, E = response(k, lam, steps)
                print(f"k={k:g}  grid={steps}  D_Q={D:.9f}  kGZ={V:.9f}  E/k²={E:.9f}")

