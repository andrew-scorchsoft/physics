import mpmath as m
import sympy as s
m.mp.dps=45
L,x,y=s.symbols('L x y',positive=True)
t=s.Matrix([L*x,L*y,L*(1-x-y)])
assert s.factor(t.jacobian([L,x,y]).det())==L**2
S=s.expand((t[0]*t[1]+t[0]*t[2]+t[1]*t[2])/L**2)
assert s.simplify(S-(x*y+x*(1-x-y)+y*(1-x-y)))==0
I=-2*m.quad(lambda u:m.log(u)/(1-u+u*u),[0,.5,1])
cl=4/m.sqrt(3)*m.im(m.polylog(2,m.exp(1j*m.pi/3)))
# independent nested simplex after y=(1-x)t, no analytic x integral
Ip=m.quad(lambda u:m.quad(lambda v:1/(u+(1-u)*v*(1-v)),[0,.5,1]),[0,.01,.5,1])
assert abs(I-cl)<m.mpf('1e-40') and abs(I-Ip)<m.mpf('1e-35')
# exact geometric vertex wedge bound from x=1-u
eps=m.mpf('.05')
W=m.quad(lambda u:m.quad(lambda v:1/(1-u+u*v*(1-v)),[0,1]),[0,eps])
assert 0<W<=-m.log(1-eps)
print('projective integral',m.nstr(I,30),'vertex wedge',m.nstr(W,20))
