import sympy as s
import mpmath as m
p=s.symbols("p", real=True)
a=(3-p)/2
rat=[1,a/2,a*(a+1)/6]
curv=s.expand(rat[2]-2*rat[1]+rat[0])
stat=s.expand((3*rat[2]-4*rat[1]+rat[0])/3)
assert s.simplify(curv-(p+1)*(p+3)/24)==0
assert s.simplify(stat-(p-1)*(p+1)/24)==0
assert curv.subs(p,1)==s.Rational(1,3)
assert s.diff(curv,p).subs(p,1)==s.Rational(1,4)
assert stat.subs(p,1)==0
assert s.diff(stat,p).subs(p,1)==s.Rational(1,12)
m.mp.dps=35
for pp in [m.mpf('.5'),m.mpf('1.0'),m.mpf('1.8')]:
    z=m.quad(lambda z:z**(2+pp)*m.exp(-z)/2,[0,1,m.inf])
    y=[z*m.quad(lambda r:2*r**(2+2*n-pp)*m.exp(-r*r),[0,1,m.inf])/m.gamma(n+2) for n in range(3)]
    C=m.gamma(3+pp)*m.gamma((3-pp)/2)/2
    assert abs(y[2]-2*y[1]+y[0]-C*(pp+1)*(pp+3)/24)<m.mpf('1e-25')
    assert abs((3*y[2]-4*y[1]+y[0])/3-C*(pp-1)*(pp+1)/24)<m.mpf('1e-25')
t=m.mpf('.03'); k=4*m.pi**m.mpf('1.5'); hstar=m.mpf('.8')
Y=lambda n,p:(t/k)**p*m.gamma(3+p)*m.gamma(n+(3-p)/2)/(2*m.gamma(n+2))
ys=[m.diff(lambda pp: Y(n,pp),1)-m.log(hstar)*Y(n,1) for n in range(3)]
assert abs(ys[2]-2*ys[1]+ys[0]-(t/k)*(m.log(t/(k*hstar))+m.mpf(31)/12-m.euler/2))<m.mpf('1e-25')
assert abs((3*ys[2]-4*ys[1]+ys[0])/3-t/(4*k))<m.mpf('1e-25')
print("Signed Mellin factors and logarithmic coefficients passed.")
