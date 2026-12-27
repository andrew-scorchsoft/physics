"""Local scattering identities for incoming.md. These do not verify the global estimates."""
import sympy as s


def check():
    x,y,v,w,r,z,b = s.symbols("x y v w r z b", real=True)
    f = s.Function("f")(r)
    m2 = s.Function("m2")(r)
    u = s.Function("u")(v,r)
    psi = r*u
    # Inverse radial metric in the advanced chart, 4D volume density r^2.
    g = s.Matrix([[-f,1],[1,0]])
    grad = g.inv()*s.Matrix([u.diff(v),u.diff(r)])
    eq = sum((r*r*grad[i]).diff(c) for i,c in enumerate([v,r]))/r**2 - m2*u
    reduced = (2*psi.diff(v)+f*psi.diff(r)).diff(r)-(f.diff(r)/r+m2)*psi
    assert s.simplify(reduced-r*eq) == 0
    # Right-moving and left-moving null derivatives.
    h = s.Function("h")(v,w)
    eta_derivative = h.diff(v)-h.diff(w)
    time_derivative = h.diff(v)+h.diff(w)
    assert s.expand(eta_derivative**2-time_derivative**2+4*h.diff(v)*h.diff(w)) == 0

    # Apply the differential operator to the integrated kernel using Leibniz.
    W = s.Function("W")
    V = s.Function("V")
    K = s.Integral(W(z,y),(z,v-2*(x-y),v))/2
    assert s.simplify(K.diff(x,x)+2*K.diff(x,v)) == 0
    assert s.simplify(K.subs(y,x).doit()) == 0
    assert s.simplify((V(y)*K.diff(x)).subs(y,x).doit()-V(x)*W(v,x)) == 0
    # Check the exact weight majorant on the three linear regions y<=x.
    a,c,d = s.symbols("a c d", positive=True)
    for X,Y in [(a+c,a),(a,-c),(-a,-a-c)]:
        gap = (d+s.Abs(Y))*(d+s.Max(X,0))-(X-Y)*(d+s.Max(Y,0))
        assert s.expand(gap).is_nonnegative
    print("radial equation, null product, retarded kernel and first moment weight: OK")


if __name__ == "__main__":
    check()
