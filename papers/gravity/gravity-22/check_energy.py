"""Exact local checks for the critical scalar and longitudinal estimates.

Python 3.10+, SymPy. This does not prove the analytic matching, estimates
at the endpoints, or the physical reduction to master variables.
"""
from sympy import Rational as R, cancel, diff, series, symbols


def zero(expression):
    remainder = cancel(expression)
    assert remainder == 0, remainder


def scalar():
    A, C, n, k, G, S, L, c = symbols("A C n k G S Lambda cosL")
    I = n*(G - 1)
    u, H = k*G**2, G*(G + S)
    dn = -(3-u)*n-C
    dG = (-(2+S)*A/8-dn*(G-1))/n
    rates = {A: (1-k*H)*A, C: -A, n: dn, G: dG, S: -L*k*G*c}

    def dot(expr):
        return sum(diff(expr, z)*rate for z, rate in rates.items())

    P, a0 = 2*((1+u)*C+A), 4*n*G*dG
    zero(dot(I)+(2+S)*A/8)
    Bs = -8*dot(I*G)+(S*(2+S)+L*c)*A/2
    zero(-dot(P)+k*dot(a0)-(k*a0)**2/(4*n*u)-k**2*G**2*Bs)
    a = k*a0+8*k**2*G**3*I
    reserve = (S*(2+S)+L*c)*A/2-16*k*I**2*G**2/n
    zero(-dot(P)+dot(a)-a**2/(4*n*u)-k**2*G**2*reserve)
    zero(4*u*C-a-4*k*G*(C-(3+u)*I+(2+S)*A/8))
    Y, dY = symbols("Y dY")
    zero(4*n*u*dY**2+2*a*Y*dY+(dot(a)-dot(P))*Y**2
         -4*k*n*(G*dY+dG*Y+2*k*G*(G-1)*G*Y)**2
         -k**2*G**2*reserve*Y**2)


def longitudinal():
    r, A, C, a, u, n = symbols("r A C a u n")
    Y, Z, M, X, U = symbols("Y Z M X U")
    dP, da, E = symbols("dP da E")
    D, beta = C/(1-r), r/(2-r)
    B = r*M-A*Z/(2*D)
    dY, dM = X-B+r*u*Y, U+B-r*u*Y
    dr = r*(1-r)*(A/C-1-u)
    Fg = -2*C*beta*M**2
    dFg = diff(Fg, r)*dr-diff(Fg, C)*A+diff(Fg, M)*dM
    # Omit the nonnegative electric derivative square on both sides.
    Qm = (4*n*u*X**2+4*n*U**2+4*D*B**2+8*u*C*Y*B
          +(4*u*r*D-4*u**2*C*r-dP)*Y**2+2*E*Y*Z+A*Z**2
          + da*Y**2+2*a*Y*dY)
    square = 4*n*u*(X+a*Y/(4*n*u))**2
    T = -dP+da-a**2/(4*n*u)
    bulk = (square+4*n*U**2+4*D*(B+(4*u*C-a)*Y/(4*D))**2
            +(T-(4*u*C-a)**2/(4*C)+r*a**2/(4*C)+4*u*r*D)*Y**2
            +2*E*Y*Z+A*Z**2)
    zero(Qm-bulk)
    W = 4*r/((1-r)*(2-r)**2)
    inner = (square+4*n*(U-C*beta*M/(2*n))**2
             +(T+4*u*r*D-4*u**2*C*r+2*a*r*u)*Y**2
             +(A+A**2/D)*Z**2
             +(C*W+2*A*beta**2+2*C*diff(beta, r)*r*(1-r)*u
               -C**2*beta**2/n)*M**2
             +r*(8*u*C-2*a+4*C*beta*u)*M*Y-2*A*(r+beta)*M*Z
             +(2*E-(4*u*C-a)*A/D)*Y*Z)
    zero(Qm+dFg-inner)
    zero(beta**2/W-r*(1-r)/4)
    zero(2*(r+beta)**2/W-r*(1-r)*(3-r)**2/2)


def limits():
    x, L = symbols("x Lambda")
    G0 = 1+4*x**3/(5+5*x+5*x**2-3*x**3)
    n0 = 5/(12*x**3)-R(2,3)+x/4
    zero(n0*(G0-1)-(1-x)/3)

    def dot(expr):
        return x*diff(expr, x)

    w = dot(G0**-2)+dot(dot(G0**-2))
    zero(series(w, x, 0, 5).removeO()+96*x**3/5-32*x**4)
    zero(1-R(25,9)/(L/2+R(20,9))-(1-50/(40+9*L)))
    assert 1-R(50,40+9*16) == R(67,92)
    cost = 4*(1+x/3)**2/(x*(2-x))
    zero(diff(cost, x)-8*(x+3)*(4*x-3)/(9*x**2*(2-x)**2))
    assert cost.subs(x, 1) <= cost.subs(x, R(3,7)) == R(256,33)
    assert R(256,33)+R(8,9) < R(87,10) < R(88,10) < R(80,9)
    assert R(9,8)/3 < R(38,100)
    assert R(40,9) < R(9,2)
    assert R(9,2)**2/(4*R(3,5)) < R(87,10)
    assert R(1,1)-R(38,100)-R(3,5) > R(1,100)
    assert R(1,1)-50/(40+9*R(80,27)) == R(1,4)


if __name__ == "__main__":
    scalar()
    longitudinal()
    limits()
    print("Critical scalar, wave and charge identities passed.")
