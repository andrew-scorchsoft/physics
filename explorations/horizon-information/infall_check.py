"""Proper-time evolution and an independent thin-shell quadrature for infall.md."""
from math import exp, sqrt, log, expm1
from scipy.integrate import solve_ivp, quad
import sympy as sp


def geometry():
    v,r,b,a,V = sp.symbols("v r b a V", positive=True)
    m = sp.Function("m")(v)
    F = a*a-(b-r)**2-2*m/r
    g = sp.Matrix([[-F,1],[1,0]])
    inv = g.inv()
    z = v,r
    def ch(i,j,k):
        return sum(inv[i,l]*(g[l,j].diff(z[k])+g[l,k].diff(z[j])-g[j,k].diff(z[l]))/2
                   for l in range(2))
    # Curvature component R^r_rrv, radial geodesic acceleration after normalisation.
    R = ch(1,1,0).diff(r)-ch(1,1,1).diff(v) + sum(
        ch(1,1,i)*ch(i,1,0)-ch(1,0,i)*ch(i,1,1) for i in range(2))
    assert sp.simplify(R-1-2*m/r**3) == 0
    u = [V, (F*V*V-1)/(2*V)]
    acc = [-sum(ch(i,j,k)*u[j]*u[k] for j in range(2) for k in range(2)) for i in range(2)]
    assert sp.simplify(acc[0]+(b-r+m/r**2)*V**2) == 0
    assert sp.simplify(acc[1]+b-r+m/r**2+m.diff(v)*V**2/r) == 0


def run(a, C=2, delta=0.125):
    b = sqrt(1-a*a)/2
    r0 = b-C*a
    peak = (2*b+sqrt(b*b+3*a*a))/3
    m = peak*(a*a-(b-peak)**2)/2
    mu = m/a**2
    d = mu/(r0*(1+C))
    limit = log(1+1/(4*C*(1+C)))
    def quadrature(stop):
        # y=C*a*exp(z), derivative from the post-shell conserved energy.
        def integrand(u):
            z = length-u*u
            y = C*a*exp(z)
            r = b-stop - stop*expm1(-u*u)
            if r <= 0:
                return 2*u
            extra = 2*C*d+d*d+2*mu*(y-C*a)/(r*r0)
            return 2*u*(1-1/sqrt(1+extra*exp(-2*z)/C**2))
        length = log(stop/(C*a))
        return quad(integrand, 0, sqrt(length), epsabs=2e-11, epsrel=2e-11,
                    points=[10.0**(-n) for n in range(1,8)], limit=500)[0]
    thin, full = quadrature(delta), quadrature(b)
    assert abs(full-limit) < 2*a and 0 <= full-thin < 100*a*a*abs(log(a))

    def evolve(width, delay=0):
        # Smooth mass profile specified along the worldline, which has v_dot>0.
        # The extra derivative variable is the response integral in the theorem.
        def fun(t, state):
            y, w, A, J, K, _ = state
            r = b-y
            x = min(1,max(0,(t-delay)/width))
            M = mu*x**3*(10-15*x+6*x*x)
            Mt = 30*mu*x*x*(1-x)**2/width
            return (w, y+a*a*M/r**2+a*A*Mt/r, -(y+a*a*M/r**2)*A**2/a,
                    K, (1+2*a*a*M/r**3)*J, exp(-t)*A*Mt)
        def end(t, state):
            return state[0]-delta
        end.terminal = True
        start = [C*a,C*a,1/(1+C),1,1,0]
        T0 = log(delta/(C*a))
        for lo,hi in ((0,delay), (delay,delay+width), (delay+width,T0+0.1)):
            if hi == lo:
                continue
            sol = solve_ivp(fun, (lo,hi), start, method="DOP853", events=end,
                            rtol=2e-12, atol=2e-14)
            assert sol.success
            start = sol.y[:, -1]
        T = sol.t_events[0][0]
        assert abs(T0-T-log(1+start[-1]/(2*C*b))) < 2*a
        assert abs(start[3]*exp(-T)-1) < 10*a*a*T+1e-10
        return T0-T
    fast, slow, later = evolve(1e-5), evolve(0.3), evolve(0.3,0.7)
    assert 0 < later < slow < fast < thin+1e-8 and abs(fast-thin)<1e-6
    print(f"alpha={a:g}: thin to cutoff={thin:.9f}, to centre={full:.9f}, "
          f"fast={fast:.9f}, slow={slow:.9f}, delayed={later:.9f}, limit={limit:.9f}")


if __name__ == "__main__":
    geometry()
    for alpha in (1e-2,1e-3,1e-4,1e-5):
        run(alpha)
