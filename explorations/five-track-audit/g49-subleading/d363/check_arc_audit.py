"""Independent controls for AUDIT-ARC.md. No physical instanton data fitted."""
import mpmath as mp
import sympy as sp


def check_counting():
    i4, i10, v10, fi, fe, r, q, loop = sp.symbols("i4 i10 v10 fi fe r q loop")
    d = i10 - v10
    derivatives = 2 + r + 2*i4 + 2*v10 - fi - fe/2
    propagators = -2*(i4 + i10) + fi
    amplitude = derivatives + propagators + fe/2 + 4*loop + 6*d
    assert sp.expand(amplitude - 2 - r - 4*(loop+d)) == 0
    cut = sp.expand(2*amplitude + 2*r + 8*q - 4 - 8*(loop+d))
    assert cut == 4*r + 8*q
    assert [(a,b) for a in range(4) for b in range(3)
            if 0 < cut.subs({r:a, q:b}) <= 8 and (a,b) != (1,0)] == [(0,1),(2,0)]

    # The area of S^5 and the radial delta's Jacobian.
    s, c = sp.symbols("s c", positive=True)
    area = 2*sp.pi**3/sp.gamma(3)
    assert sp.simplify(area*s**2/2/(2*sp.pi)**6 - s**2/(128*sp.pi**3)) == 0
    assert sp.solve(2*c - 4*sp.pi*c**2/(64*sp.pi**2), c) == [32*sp.pi]


def check_window():
    # Fixed transfer r=1, an antisymmetric delta pair at u=1/3,2/3
    # lies in both massless cuts. Its jump is invisible at generic rays.
    e = sp.Symbol("e", positive=True)
    a, b = sp.Rational(1, 3), sp.Rational(2, 3)
    for m in (2, 4):
        z = [sp.I*j*e for j in range(1, m+2)]
        def control(s):
            return e**5 * (1/(e*a-s) - 1/(e*b-s))
        exact = sum(control(s)/sp.prod(s-t for t in z if t != s) for s in z)
        def kernel(u):
            return 1/sp.prod(u-sp.I*j for j in range(1, m+2))
        factor = sp.simplify(kernel(a) - kernel(b))
        assert factor != 0
        assert sp.simplify(exact - e**(4-m)*factor) == 0

    # At a physical cut the Mellin reconstruction's compensator
    # cancels the leading high-n divergence independently of s.
    n, h, s = sp.symbols("n h s")
    def v(x):
        return x**2 + h**2 + (h-x)**2
    k = 1/(n-s) + 1/(n-h+s)
    assert sp.cancel((v(s)-v(n))*k + 2*(2*n-h)) == 0
    w = sp.Symbol("w")
    a = ((1+w)**h - (1-w)**h)/(2*h)
    for j in range(1, 13):
        actual = sp.diff(a,w,j).subs(w,0)/sp.factorial(j)
        expected = (j % 2)*sp.prod(i-h for i in range(1, j))/sp.factorial(j)
        assert sp.cancel(actual - expected) == 0


def check_disk():
    # Quadrature of a real-domain Mellin integral, no pole truncation.
    with mp.workdps(52):
        def beta(a,b):
            return mp.gamma(-a)*mp.gamma(-b)*mp.rgamma(1-a-b)
        for val in ("-0.4", "0.003", "0.18", "0.49"):
            h = mp.mpf(val)
            for s in (h/2 + 0.67j, mp.mpc("0.19", "0.5")):
                def integrand(w):
                    # Stable cancellation of the two powers at w near zero.
                    a = mp.exp(h*mp.log1p(w))
                    diff = -a*mp.expm1(h*(mp.log1p(-w)-mp.log1p(w)))
                    return (w**(-s-1) + w**(s-h-1))*diff/(2*h)
                mellin = mp.quad(integrand, [0, mp.mpf("0.5"), 1])
                t, u = -h, h-s
                gamma_sum = beta(s,t) + beta(t,u) + beta(u,s)
                assert abs(mellin + gamma_sum/2) < mp.mpf("1e-28"), (h,s,mellin,gamma_sum)
        for m, target in ((2, mp.mpf("0.5")), (4, mp.pi**2/24)):
            moment = 4*mp.zeta(m, mp.mpf("0.5"))/(mp.pi**2*2**m)
            assert abs(moment-target) < mp.mpf("1e-47")


if __name__ == "__main__":
    check_counting()
    check_window()
    check_disk()
    print("IR multiplicities, normalisation, overlap, 12 levels, 8 Mellin tests and moments pass")

