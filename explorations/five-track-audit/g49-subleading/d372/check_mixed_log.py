from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=40
def harm(n): return sum((F(1,k) for k in range(1,n+1)),F(0))
def cur(y): return y[2]+y[0]/3-4*y[1]/3
r=[harm(2)-harm(n+1) for n in range(3)]
h=[(harm(3)-harm(n))/F(n+1) for n in range(3)]
assert r==[F(1,2), F(0),-F(1,3)]
assert h==[F(11,6),F(5,12),F(1,9)]
assert cur(r)==-F(1,6) and cur(h)==F(1,6)
# Independent direct quadratures for Gamma moments, including scalar divergence
q=lambda a,f:mp.quad(lambda x:x**(a-1)*mp.exp(-x)*f(x),[0,1,mp.inf])/mp.gamma(a)
tol=mp.mpf('1e-32')
for n in range(5):
    a=mp.mpf(n)+mp.mpf('1.5')
    er=q(a,mp.sqrt); eir=q(a,lambda x:x**(-mp.mpf('0.5')))
    ru=q(3,mp.log)*er-q(a,lambda x:mp.sqrt(x)*mp.log(x))
    hu=(q(3,lambda u:u*mp.log(u))*eir-q(3,lambda u:u)*q(a,lambda x:mp.log(x)/mp.sqrt(x)))/3
    assert abs(ru/er-(mp.digamma(3)-mp.digamma(n+2)))<tol
    assert abs(hu/er-(mp.digamma(4)-mp.digamma(n+1))/(n+1))<tol
    s=q(3,lambda u:(u-3)*mp.log(u))*er-q(3,lambda u:u-3)*q(a,lambda x:mp.sqrt(x)*mp.log(x))
    assert abs(s/er-1)<tol
print('exact curvature:',cur(r),cur(h),'actual scalar divergence logarithmic dressing: affine; 5 independent quadrature rows pass')
