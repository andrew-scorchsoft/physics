"""Local symbolic checks for Gravity 09. No numerical input or boundary solving."""
import sympy as sy

b, q, H, e, E, Ep, Epp, L, Lp = sy.symbols("b q H e E E_phi E_phiphi L L_phi")
chi, v, ell = sy.symbols("chi dot_chi ell")
u = e**2/4
R = H/(q*b**3)

# dot = b d/db. E includes explicit electric dependence b^4 L / 2.
flow = {
    b: b, q: u*q, H: (3+u)*H+E/2, e: (Ep-E*e/2)/H,
    L: Lp*e, E: Ep*e+2*b**4*L, Ep: Epp*e+2*b**4*Lp,
    ell: e*v/2, chi: v,
}


def dot(x):
    return sy.factor(sum(sy.diff(x, a)*z for a, z in flow.items()))


def zero(name, x):
    if sy.cancel(x) != 0:
        raise ArithmeticError(name)
    print("ok", name)


zero("spatial constraint", dot(R)-E/(2*q*b**3))
zero("scalar", dot(R*e)-Ep/(q*b**3))
C = (u-3)*R-dot(R)
zero("electric flux", dot(C)+b*L/q)
A = (C*(1+u)-dot(C))/3
# L_op(e) is the fixed-flux operator, unrelated to the function L.
op_e = -dot(R*dot(e))/b + (Epp/(q*b**4)-dot(R*e**2)/(2*b))*e
zero("scalar form", e*op_e+6*dot(A)/b)

# Check that the constrained static variation solves the zero-frequency
# equation after the fixed-mass identity delta R / R = e chi/2 - ell.
delta_R = R*(e*chi/2-ell)
zero("linearised spatial constraint", dot(delta_R)-(Ep*chi-ell*E)/(2*q*b**3))
zero("metric correction", dot(e*delta_R)+ell*Ep/(q*b**3)-dot(R*e**2)*chi/2)

r, eps, bc = sy.symbols("r eps bc", positive=True)
d = bc*r-2*bc*eps*r**5
Q = sy.exp(eps*r**4/4)
f = 1-sy.integrate(sy.series(3*bc**3*r**2*(1-d)/Q, r, 0, 7).removeO(), (r, 0, r))
inv_z = 3*Q*sy.diff(d, r)/bc
potential = 2*Q*(-3*(1-d)*(r*bc)**3-(3-eps*r**4)*Q*f)-(r*bc)**4*inv_z/2
zero("common coupling", inv_z-3*Q*(1-10*eps*r**4))
zero("vacuum Taylor data", sy.series(potential, r, 0, 8).removeO()
     + 6 + eps*r**4 + sy.Rational(8, 7)*bc**3*eps*r**7)
