import mpmath as m
m.mp.dps=55
pi=m.pi
def G(x):return pi*pi/(4*x*m.ellipk(x)**2)
def H(x):return pi*pi/(4*(1-x)*m.ellipk(x)**2)
# H integral after y=-log(1-x), avoiding endpoint loss; tail ~1/(y+log16)^2
# Direct Legendre/nome identity proves exact difference; evaluate G subtraction numerically.
IG=m.quad(lambda x:G(x)-1/x,[m.mpf('1e-25'),m.mpf('.01'),m.mpf('.5'),m.mpf('.99'),1])
I1=-m.mpf('1.5')-IG; I2=-1+m.log(16)-IG
assert abs((I1-I2)+m.mpf('.5')+m.log(16))<m.mpf('1e-50')
for x in map(m.mpf,['.1','.3','.7','.9']):
    K=m.ellipk(x);E=m.ellipe(x);d=1-x
    assert abs(m.diff(G,x)+pi*pi*E/(4*K**3*x*x*d))<m.mpf('1e-45')
    assert abs(m.diff(H,x)-pi*pi*(K-E)/(4*K**3*x*d*d))<m.mpf('1e-45')
    assert abs(m.diff(lambda u:-pi*m.ellipk(1-u)/m.ellipk(u),x)-G(x)-H(x))<m.mpf('1e-45')
print('elliptic finite parts', m.nstr(I1,20),m.nstr(I2,20),m.nstr(I1-I2,20))
