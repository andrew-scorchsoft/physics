"""Compare both shooting directions in events_optimum.md. H_Lambda = 1."""

from math import sqrt
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from events_check import dust_radius, LAMBDA, RN, Y0


def check(yb):
    rb = dust_radius(yb)
    p = yb*(sqrt(1+yb**3)*rb-1)
    j = quad(lambda u: (1-LAMBDA*dust_radius(u)**2)/(u**2*sqrt(1+u**3)),
             yb, Y0, epsabs=1e-14, epsrel=1e-13)[0]
    lower = (j*p)**2/(4*(RN**2-rb**2))
    last = 1.5*j*j*yb**5/4

    def backward(rate):
        def ode(r, y):
            # Extend the square root by zero for trial stages at the boundary.
            return [2*(1-LAMBDA*r**2)*sqrt(max(0, y[0]))-8*r*rate]

        trial = solve_ivp(ode, (RN, rb), [0.0], rtol=1e-12, atol=1e-16,
                          method="DOP853")
        assert trial.success
        return trial.y[0, -1]-(j*p)**2

    def forward(rate):
        def ode(v, state):
            r, momentum = state
            return [momentum/(2*r), (1-LAMBDA*r*r)*momentum/(2*r)-2*rate]

        def stop(v, state):
            return state[1]

        stop.terminal = True
        trial = solve_ivp(ode, (0, 100), [rb, j*p], events=stop, method="DOP853",
                          rtol=1e-12, atol=1e-15)
        assert trial.success and len(trial.t_events[0]) == 1
        return trial.y[0, -1]-RN

    star = brentq(backward, lower, 100*lower, xtol=1e-14)
    other = brentq(forward, lower, 100*lower, xtol=1e-14)
    assert lower < star and abs(star-other) < 4e-11
    print(f"{yb:6.3f}  {lower:.8f}  {last:.8f}  {star:.8f}  {abs(star-other):.2g}")
    return last > star


if __name__ == "__main__":
    print("   y_b  lower       last        star        disagreement")
    dominant = [check(y) for y in (4.0, 3.0, 2.8, 2.791)]
    assert dominant == [True, False, False, False]
