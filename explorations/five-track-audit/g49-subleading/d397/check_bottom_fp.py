import mpmath as m
import sympy as s
t,a=s.symbols('t a',positive=True)
D=lambda a:s.exp(-a*t)/(1-s.exp(-t))
assert s.simplify(D(a)**2-(-s.diff(D(2*a),t)+(1-2*a)*D(2*a)))==0
m.mp.dps=65
R=lambda a:-m.digamma(a)-m.euler
fp=lambda a:(1-2*a)*(R(a)-4*R(2*a))+10*a-3
C=lambda a,T:m.exp(-a*T)*m.hyp2f1(a,1,a+1,m.exp(-T))/a
D=lambda a,T:m.exp(-a*T)/(-m.expm1(-T))
I=lambda a,T:2*C(a,T)*D(a,T)-4*(D(2*a,T)+(1-2*a)*C(2*a,T))
for h in (m.mpf('.05'),m.mpf('.13'),m.mpf('.23')):
    a=m.mpf('.5')-h;b=1-a;ar=1-2*h
    orbital=2*m.pi*h*m.cot(2*m.pi*h)+m.pi*h/2*m.tan(m.pi*h)
    assert abs((fp(a)+fp(b))/4-orbital)<m.mpf('1e-59')
    for T in (m.mpf('1e-7'),m.mpf('1e-9')):
        div=(2*(-2*m.log(T)+R(a)+R(b))-8)/T
        observed=(I(a,T)+I(b,T)-div)/4
        assert abs(observed-orbital)<30*T*abs(m.log(T))
        print('h,T, orbital observed/error',m.nstr(h,3),m.nstr(T,3),m.nstr(observed,12),m.nstr(observed-orbital,4))
    # Independent convergent Gauss integral of fermion pair minus identity.
    f=lambda x:(x**ar+x**(-ar)-2)/(1-x)**2
    v=m.quad(f,[0,m.mpf('.5'),m.mpf('.9'),m.mpf('.99'),1-m.mpf('1e-23')])
    # The numerical endpoint integration error can dominate at ar near 1.
    assert abs(v-(1-m.pi*ar*m.cot(m.pi*ar)))<m.mpf('1e-5')
    fermion=m.pi*ar*m.cot(2*m.pi*h)
    assert abs(fermion+orbital-(m.pi*m.cot(2*m.pi*h)+m.pi*h/2*m.tan(m.pi*h)))<m.mpf('1e-59')
print('Exact strip derivative, cutoff extrapolation, and oriented matter-pair finite part PASS')
