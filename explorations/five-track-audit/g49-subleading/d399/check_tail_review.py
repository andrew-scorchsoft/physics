"""Independent D399 review: scale/signed tails/exceptional modes/Mellin. No physics asserted."""
import mpmath as m
m.mp.dps=45
# Direct scaled integral, avoids spectral truncation. Cauchy density characteristic is e^-a|u|.
a=m.mpf('1.7')
def normalized(z,character):
    # Independent integration in v = sqrt(z)u; tails beyond v=18 < exp(-154)
    return m.sqrt(2/m.pi)*m.quad(lambda v:m.exp(-z*(m.cosh(v/m.sqrt(z))-1))*character(v/m.sqrt(z)),[0,1,3,7,12,18])
for n in [1,2,3]:
    y=m.mpf('3000000'); z=2*m.pi*n*y
    # A finite real mode and two exceptional real-order Bessel contributions.
    def base(u):return m.mpf('.3')*m.cos(m.mpf('1.9')*u)+m.mpf('.7')*m.cosh(m.mpf('.2')*u)+m.cosh(m.mpf('.4')*u)
    B=normalized(z,base)
    # R for a fixed exceptional imaginary t; integer first correction, checked vs direct Bessel.
    nu=m.mpf('.2'); R=normalized(z,lambda u:m.cosh(nu*u))
    K=m.sqrt(2*z/m.pi)*m.exp(z)*m.besselk(nu,z)
    assert abs(R-K)<m.mpf('1e-37')
    assert abs(z*(R-1)-(4*nu**2-1)/8)<m.mpf('1e-7')
    # signed Cauchy-minus-atom preserves leading coefficient of base; difference gives half order
    for sign in [-1,1]:
        Rnew=normalized(z,lambda u:base(u)+sign*(m.exp(-a*u)-1))
        # normalized physical e^z F_n = R/(2 sqrt(n))
        measured=m.sqrt(y)*(Rnew-B)/(2*m.sqrt(n))
        exact=-sign*a/(2*m.pi*n)
        assert abs(measured-exact)<m.mpf('1e-4')
        tailC=sign*2*a/m.pi
        assert abs(exact+tailC/(4*n))<m.mpf('1e-42')
print('finite real / imaginary Bessel normalization and signed Cauchy half-order: n=1,2,3 pass')
# Direct eta logarithm product coefficient with high precision at moderate y.
y=m.mpf('0.7'); N=128
for n in [1,2,3]:
    f=0
    for j in range(N):
        x=m.mpf(j)/N
        q=m.exp(2*m.pi*1j*x-2*m.pi*y)
        eta_logreal=-m.pi*y/12+sum(m.log(abs(1-q**k)) for k in range(1,20))
        f+=-2*m.pi**4*(m.log(y)+4*eta_logreal)*m.exp(-2*m.pi*1j*n*x)/N
    sigma=sum(m.mpf(1)/d for d in range(1,n+1) if n%d==0)
    assert abs(f-4*m.pi**4*sigma*m.exp(-2*m.pi*n*y))<m.mpf('1e-37')
# Independent Mellin quadrature in log y for seed y^alpha/(1+M y)^beta.
alpha=m.mpf('2.1'); beta=m.mpf('2.4'); M=m.mpf('3.2')
for t in [m.mpf('0'),m.mpf('1.25'),m.mpf('-2.5')]:
    integral=m.quad(lambda u:m.exp((alpha-m.mpf('.5')-1j*t)*u)/(1+M*m.exp(u))**beta,[-m.inf,-4,0,4,m.inf])
    s=alpha-m.mpf('.5')-1j*t
    formula=m.beta(s,beta-s)*M**(-s)
    assert abs(integral-formula)<m.mpf('1e-37')
print('reference eta Fourier and radial Mellin beta normalization: pass')
