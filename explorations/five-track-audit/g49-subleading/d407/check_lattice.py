"""Direct transforms for the IIB eight-derivative comparison. No soft recursion."""
import sympy as S
import mpmath as mp

z, eps = S.symbols('z eps', positive=True)
h = S.Rational(3, 2)


def bessel(n, order=5):
    term = out = S.S.One
    for j in range(1, order+1):
        term *= (4*n*n-(2*j-1)**2)*eps/(8*j)
        out += term
    return out


def transform(w):
    # Expand (t-i)^(2w)/(1+t^2)^(w+3/2). Replace t by i d/dz.
    n = abs(w)
    s = 1 if w >= 0 else -1
    J = 2*S.sqrt(S.pi)*(z/2)**(n+1)*S.besselk(n+1,z)/S.gamma(h+n)
    for _ in range(2*n):
        J = S.I*(S.diff(J,z)-s*J)
    return S.expand(J)


def scaled(w):
    # Strip exp(-z) sqrt(pi/(2z)), and leading 2z.
    expr = transform(w).subs(z, 1/eps).replace(
        lambda f: f.func == S.besselk, lambda f: bessel(f.args[0]))
    return S.expand(expr*eps/2 * S.rf(h,w)*(-eps/2)**w)


def check():
    ratios = {}
    for w in range(5):
        ratios[w] = S.series(scaled(w)/scaled(0),eps,0,3).removeO()
        assert ratios[w].coeff(eps,1) == -S.Rational(w*(w-1),2)
    neg = transform(-1).subs(z, 1/eps).replace(
        lambda f: f.func == S.besselk, lambda f: bessel(f.args[0]))
    neg = S.series(-h*eps**2/4*neg/scaled(0),eps,0,3).removeO()
    assert ratios[1] == 1+neg and neg == 3*eps**2/16
    # 1/z = 1/(2 pi y) for k=1. Independent of the worldsheet A0.
    c = [scaled(w).coeff(eps,1)/32 for w in range(5)]
    a0 = c[2]-2*c[1]+c[0]
    a1 = c[1]-c[0]-4*a0
    a2 = c[0]-4*a1-6*a0
    for N in range(4,9):
        assert c[N-4] == S.binomial(N,2)*a0+N*a1+a2
    print('leading-normalised ratios',ratios,'opposite',neg)
    print('C(4)..C(8)',c,'interpolation',a0,a1,a2)
    assert (a0,a1,a2)==(-S.Rational(1,32),S.Rational(1,8),-S.Rational(77,256))


def quadrature():
    # Direct Fourier integral in t at finite z; no Whittaker or modular derivative.
    mp.mp.dps = 24
    for x in (mp.mpf('1.7'),mp.mpf('4.2')):
        for w in (0,1,-1,2):
            val = 2*mp.quadosc(lambda u: mp.re(mp.exp(-1j*x*u)*
                ((u-1j)/(u+1j))**w)/(1+u*u)**mp.mpf('1.5'),[0,mp.inf],omega=x)
            exact = S.lambdify(z,transform(w),'mpmath')(x)
            assert abs(val-exact)<mp.mpf('1e-18')
    print('oscillatory Fourier quadratures passed')


if __name__=='__main__':
    check()
    quadrature()
