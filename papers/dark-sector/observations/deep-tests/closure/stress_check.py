"""Independent symbolic audit of the interacting dark sector in Newtonian gauge."""
import sympy as s

a, H, x, v, rho, U1, U2, k2 = s.symbols('a H x v rho U1 U2 k2', nonzero=True)
q, P, n, t, psi, fprime = s.symbols('q P n t psi fprime')
# v=x', P=delta x'−x' psi; n is number density contrast. All derivatives conformal.
state = {
    a: a*H,
    x: v,
    v: -2*H*v-a**2*(U1-rho/x),
    rho: -3*H*rho-rho*v/x,
    U1: U2*v,
    q: P+v*psi,
    P: -2*H*P-(k2+a**2*(U2+2*rho/x**2))*q
       +3*v*fprime-a**2*(U1-rho/x)*psi+a**2*rho*n/x,
    n: -t+3*fprime,
    t: -H*t+k2*psi+(v*t-k2*q)/x
}


def prime(expr):
    return sum(s.diff(expr,symbol)*value for symbol,value in state.items())


d_rho = rho*(n-q/x) + v*P/a**2 + U1*q
d_p = v*P/a**2 - U1*q
enthalpy = rho+v*v/a**2
momentum = rho*t+k2*v*q/a**2

def residuals():
    return (s.factor(prime(d_rho)+3*H*(d_rho+d_p)-3*enthalpy*fprime+momentum),
            s.factor(prime(momentum)+4*H*momentum-k2*d_p-k2*enthalpy*psi))


if __name__ == '__main__':
    assert residuals()==(0,0)
    print('Total energy and total momentum conservation residuals both vanish identically.')
    state[t]+=2*k2*q/x
    assert residuals()==(0,2*k2*q*rho/x)
    print('Reversing the particle-force sign breaks the momentum identity by 2 k² q rho/x.')
