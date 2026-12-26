"""Screen the longitudinal gravito-electric-scalar modes of two planar branes.

Run with Python 3, NumPy, SciPy and SymPy. The output is finite_k.csv. This
is a numerical search for unstable modes at specified positive momenta,
not a proof for all momenta, finite-amplitude disturbances or all phases.

Conventions and references
--------------------------
We use Jansen, Rostworowski and Rutkowski (JRR), JHEP 12 (2019) 036,
https://arxiv.org/pdf/1909.04049v2, (2.1)-(2.4), (3.4), (3.11)-(3.14),
section 4.1 and appendices B.3 and C. Set n=2, eta=1/2, K=0, S=r=1/b.
Use F=f/b^2 for JRR's f, zeta=1/q and a=A_t. Their tortoise coordinate
points OUTWARD, dr_star=-dz. Our v=db/dz=q f. In each branch only one
scalar has a background, the other decouples because its first derivatives
in U and Z vanish on the axis. This file concerns the three coupled fields
ordered as JRR (scalar,electric,gravitational), not that spectator or the
transverse modes. Set Phi=b psi. Then

    -psi_zz+v W psi = omega^2 psi,
    W = (2v/b^2-v_b/b) I + zeta/b^2 W_JRR^(0).

Here W_JRR is the Klein-Gordon matrix before conversion to Schrodinger
form. Derivatives of U and Z in JRR are field derivatives, with the
electric background held fixed. The two combinations involving the first
and second derivatives of U can equivalently use H=U+Q^2 b^4/(2 Z),
where its explicit b^4 is held fixed in the field derivatives.

Boundary test
-------------
Assume the flat boundary metric and Maxwell source are fixed, the scalar
has alternate quantisation with no multi-trace terms, and the normalisable
falloffs are those of the specified backgrounds. Write p0=phi_b(0),
C0=C(0), Z(0)=1 and Z_b(0)=0. At fixed k>0 the JRR gauge invariants
(3.4) for a source-free mode must have vanishing b^2 scalar coefficient,
vanishing constant electric potential, and h_rx=O(b^2). For the last
statement in Fefferman-Graham gauge the order-one spatial metric term is
isotropic, so h_- is O(b) and its r derivative is O(b^2). The radius
change between the FG coordinate and b begins at cubic order. In (C.1),
(C.4) put Phi=b psi and D=2 zeta^2(k^2+q b C). To the required orders,

    varphi = -sqrt(2) b psi_0 - (p0/sqrt(2)) b^2 psi_2 + O(b^3),
    a_t = sqrt(2)/k [psi_1,b + Q psi_2/k] + O(b),
    h_rx = -sqrt(2) b/k^2 [psi_2,b + p0 psi_0/2
                           + Q psi_1/k + C0 psi_2/k^2] + O(b^2).

Consequently psi_b(0)=R psi(0). The symmetric Robin matrix R below
enters the quadratic form with a PLUS sign since b increases inwards.
Only necessary boundary data for a putative unstable mode are used.
At k=0 the field decomposition changes. The separate homogeneous test
cannot be obtained by setting k=0 in R.

Numerical criterion
-------------------
An ingoing growing mode in the upper half frequency plane decays at the
horizon in the Schrodinger problem. For a real symmetric solution of
Y_b=Y^2/v-W, Y(1)=0, finite on the whole interval, completion gives

    integral [v |psi_b|^2 + psi^* W psi] db + psi(0)^* R psi(0)
       = integral v |psi_b + Y psi/v|^2 db + psi(0)^* (R+Y(0)) psi(0).

Thus a positive boundary remainder and no Riccati pole would rule out
growth at that k. The reported eigenvalues are of the boundary remainder,
not squared frequencies or gaps. Absence of detected poles and consistency
across two resolutions are diagnostics, not interval enclosures. The
smallest remainder is of order k^4 in the sampled small-k region, while
R_22 is of order k^-2. Raw extrapolation to k=0 in double precision can
therefore manufacture a spurious sign. No claim is made below the grid.
"""
from pathlib import Path
import csv

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

R = sp.Rational
b = sp.symbols("b", real=True)
a = R(3, 100)
den = 1 - a*b**2/2
gamma = R(20021, 7928)
C0 = float(gamma) + 3
Q = 2.0
base_C = gamma + 3 - 4*b + b**3
base_f = sp.factor(1 - sp.integrate(b**2 * base_C * den, b))
v = base_f / den


def db(x):
    return sp.diff(x, b)


def profile(eps):
    """Return geometry and field derivatives in terms of inverse radius b."""
    C = base_C + eps*v*b**3
    S = 4*a/den + 4*eps*b**4
    p = sp.sqrt(S)
    ell = b*S/4  # d log(q)/db
    q = sp.exp(eps*b**6/6)/den
    Kq = -db(C)/4   # 1/(q Z)
    Z = 1/(q*Kq)
    Uq = 2*(b*db(v) - 3*v) - 2*b**4*Kq

    def dq(x):
        return db(x) + ell*x

    def h(x):
        # (q*x)_{phi phi}/q
        return (dq(dq(x)) - db(S)*dq(x)/(2*S))/S

    Hpp = q*(h(Uq) + 2*b**4*h(Kq))
    Hp = q*(dq(Uq) + 2*b**4*dq(Kq))/p
    Zp = db(Z)/p
    Zpp = db(Zp)/p

    # Independent zero-momentum cross-checks (active.py and JRR B.9-10).
    active = sp.factor(2*v/b**2 - db(v)/b + Hpp/q/b**2 - b**2*db(v*S/b)/2)
    s = 1/(sp.sqrt(Z)*C)
    grav = sp.factor(db(v*db(1/b))*b)
    electric = db(v*db(s))/s
    return sp.lambdify(
        b, (C, p, q, Z, Zp, Zpp, Hp, Hpp, v, db(v), active, electric, grav),
        "numpy", cse=True,
    )


def matrix(x, k, data):
    """JRR 3.12-14. f, S, z, fp, t, ap mean F, r, zeta, F_r, phi_r, a_r."""
    C, p, q, Z, Zp, Zpp, Hp, Hpp, v, vb, *_ = data
    b = x
    n, eta, S, z, L = 2, 0.5, 1/b, 1/q, k*k
    f = v*z/b**2
    fp = 2*b*f + z*b**2*C
    ap = z*Q*b**2/Z
    t = -p*b**2
    F = -b*z*C  # JRR calligraphic F
    D = 2*z*z*L - n*F
    P = (eta*S**2*t**2 - n)*F
    A = 4*n*eta*f*S**2*Z*ap**2*t
    V = -2*z**2*Hp
    coeff = z*S**2
    G = 2*v/b**2 - vb/b
    Y = np.zeros((len(b), 3, 3))
    Y[:,0,0]=G+coeff*(L/S**2+Hpp+t/(D**2*z**2)*(
        z**2*L/n*A + F*D*S*V + 2*eta*f*t*(F*P+4*z**4*L**2)+2*eta*F*D*t*(S*fp)))
    Y[:,1,1]=G+coeff*(L/S**2+ Z*ap**2/(D**2*z**2)*(
        n**2*F*(S*fp-2*f)+2*f*n**2*S**2*Z*ap**2+
        4*f*z**2*(n*L+L*eta*S**2*t**2)+4*z**4*L**2)
        +( Zp*V/(8*eta*z**2)+f*t*Zp/(z**2*S)-f*Zpp*t*t/(2*z**2))/Z+
        2*n*f*S*Zp*t*ap**2/(D*z**2)-
        (n*fp-f*eta*S*t*t)/(z**2*n*S)+3*f*Zp**2*t*t/(4*z**2*Z**2))
    Y[:,2,2]=G+coeff*(L/S**2+1/(n*S**2*D**2)*(
        4*n**2*L*f*S**2*ap**2*Z + 8*eta*z**2*f*S**2*t*t*L**2+
        2*n**2*F*(S*fp*2*L)+8*z**2*n*L**2*(f-S*fp)))
    Y[:,0,1]=Y[:,1,0]=coeff*(-k*np.sqrt(Z)*ap/(D**2*z)*(
        A+D*S*V+D**2*Zp/(S*Z)+2*eta*D*S*f*t*t*Zp/Z+
        4*eta*f*t*(P-n*F+6*z**2*L)))
    Y[:,0,2]=Y[:,2,0]=coeff*(L/(S*D**2)*(
        A+D*S*V+4*eta*f*t*(P+2*z**2*n*L)))
    Y[:,1,2]=Y[:,2,1]=coeff*(-k*np.sqrt(Z)*ap/(z*S*D**2)*(
        2*f*n**2*S**2*Z*ap**2 + n**2*S*fp*F+4*f*z**2*L*eta*S**2*t*t+
        D*f*n*S*t*Zp/Z+4*z**4*L**2))
    return Y


def robin(k):
    return -np.array([[0, 0, np.sqrt(.03)], [0, 0, Q/k],
                      [np.sqrt(.03), Q/k, C0/k**2]])


def interpolate(profile_fn, n, uv):
    # No raw evaluation of the matrix exactly at the AdS endpoint.
    x = np.linspace(uv, 1.0, n)
    data = profile_fn(x)
    speed = CubicSpline(x, data[8])
    tf = CubicSpline(x, data[0]*data[2])
    zero = matrix(x, 0.0, data)
    # The k=0 graviton behaves as 2/b^2. Compare relative to 1+|W|.
    for i in range(3):
        ref = data[10+i]
        residual = np.max(np.abs(zero[:, i, i] - ref)/(1 + np.abs(ref)))
        assert residual < 1e-5, (i, residual)
    assert np.max(np.abs(zero[:, 0, 1:])) == 0
    assert np.max(np.abs(zero[:, 1, 2])) == 0
    return x, data, speed, tf


def screen(grid, k, cutoff, tol):
    x, data, speed, tf = grid
    sampled = matrix(x, k, data)
    # The UV layer b~k^2/C0 is sharp at low k. Interpolate only the
    # regular numerator after stripping off the squared denominator.
    num = CubicSpline(x, sampled*(k**2 + (data[0]*data[2]*x)[:, None, None])**2)

    def potential(u):
        return num(u)/(k**2 + u*tf(u))**2

    def rhs(u, y):
        Y = y.reshape(3, 3)
        return (Y @ Y / speed(u) - potential(u)).ravel()

    # The horizon-regular branch has Y=(1-b)W(1)+O((1-b)^2).
    sol = solve_ivp(
        rhs, (1 - cutoff, 0), (cutoff*potential(1)).ravel(),
        method="DOP853", atol=tol/100, rtol=tol, max_step=.02,
    )
    if not sol.success or not np.isfinite(sol.y).all():
        raise RuntimeError(f"Riccati failure at k={k}, b={sol.t[-1]}, {sol.message}")
    Y = sol.y[:, -1].reshape(3, 3)
    assert np.max(np.abs(Y - Y.T)) < 1e-10
    return np.linalg.eigvalsh(Y + robin(k))


def main():
    momenta = (.08, .1, .125, .15, .2, .25, .3, .4, .5, .6, .75, .9,
               1, 1.25, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6,
               6.5, 7, 7.5, 8, 9, 10, 12, 15, 20)
    rows = []
    for e in [R(0), R(1, 10)]:
        fn = profile(e)
        grid1 = interpolate(fn, 2001, 2e-4)
        grid2 = interpolate(fn, 5001, 1e-4)
        for k in momenta:
            lo = screen(grid1, k, 1e-7, 1e-10)
            hi = screen(grid2, k, 1e-9, 1e-12)
            gap = abs(hi[0] - lo[0])
            rows.append([
                str(e), k, lo[0], hi[0], hi[1], hi[2], gap, gap/abs(hi[0]),
                hi[0]/k**4, int(hi[0] > 0 and lo[0] > 0),
            ])

    out = Path(__file__).with_suffix(".csv")
    with out.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["epsilon", "k", "min_coarse", "min_fine", "middle_fine",
                         "max_fine", "change_min_abs", "change_min_rel",
                         "min_fine_over_k4", "positive_both"])
        for row in rows:
            writer.writerow([row[0], *[f"{u:.12g}" for u in row[1:]]])
    print(len(rows), "tests, smallest boundary eigenvalue", min(r[3] for r in rows),
          "largest relative change", max(r[7] for r in rows))
    assert all(r[-1] for r in rows)
    assert max(r[7] for r in rows) < .05


if __name__ == "__main__":
    main()

