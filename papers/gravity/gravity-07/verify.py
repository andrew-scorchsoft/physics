"""Symbolic checks of the steps in the paper. Every line should print 'ok'."""
import sympy as sp
b,n=sp.symbols('b n',positive=True); d=n+1
phi,q,C,r,psi,sg,dr=[sp.Function(k)(b) for k in 'phi q C r psi sigma dr'.split()]
e=b*phi.diff(b); u=e**2/(2*n)
rules={q.diff(b):q*u/b, r.diff(b):(r*(u-d)-C)/b}
def D(x): return sp.diff(x,b).subs(rules)
def ok(name,x):
    x=sp.simplify(sp.expand(sp.powsimp(sp.expand(x.doit()),force=True)))
    assert x==0,(name,x); print('ok ',name)
# background: X from the constraint, K from Gauss, X_phi from the scalar equation
X=n*q*b**(n+2)*rules[r.diff(b)]; QK=-q*C.diff(b)*b**(2-n); Xp=q*b**(n+2)*D(r*e)
ok('scalar equation follows from the constraints',(D(X)-n*b**(2*n-1)*QK-Xp*phi.diff(b)))
# operator identity e.L e = -n [C(n-1+u+w)]'
QKp=D(QK)/phi.diff(b); Xpp=(D(Xp)-n*b**(2*n-1)*QKp)/phi.diff(b)
Le=-D(b*r*D(e))+(Xpp/(q*b**(n+2))-D(r*e*e)/n)*e
w=-b*C.diff(b)/C
ok('e.L e is a total derivative',e*Le+n*D(C*(n-1+u+w)))
# linear response: n(dr+sigma r)-r e psi is constant when L psi=0
s1=e*psi.diff(b)/n; dr1=(Xp*psi/(q*b**(n+2))-sg*X/(q*b**(n+2)))/n
F=n*(dr+sg*r)-r*e*psi
ok('response current is conserved',D(F).subs({dr.diff(b):dr1,sg.diff(b):s1}))
ok('response of log f',D(e*psi/n-2*sg).subs(sg.diff(b),s1)-(D(e)*psi-e*psi.diff(b))/n)
# trial function
t,a=sp.symbols('t a',positive=True); t1=2*a/(1-a)
z=1-(1-a)*t/2; G=-(z**2).diff(t)-2*z.diff(t)**2
ok('slope matches',z.diff(t)+z.subs(t,t1)/2)
ok('G exp(t) rises',(sp.exp(t)*G).diff(t)*sp.exp(-t)-(1-a)*(a-(1-a)*t/2))
ok('integral of G equals a',sp.integrate(sp.expand(G),(t,0,t1))-a)
S=sp.symbols('S'); A=(n*S-(n-1))/(n+1)
ok('exponent',-2*A/(1-A)-(2-2*(n+1)/(n*(2-S))))
# extremal neutral step: least E on 0<t<T is -d T/(T+2)
T,y,m=sp.symbols('T y m',positive=True); Ey=m*(y**2-1)+2*m*(1-y)**2/T
y0=sp.solve(sp.diff(Ey,y),y)[0]
ok('extremal energy',Ey.subs(y,y0)+m*T/(T+2)); ok('extremal length',(T/(T+2)).subs(T,t1)-a)
# definition of E: zeta e.L(zeta e) equals the integrand of (3) minus a total derivative
zt=sp.Function('zeta')(b); ze=zt*e
Lz=-D(b*r*D(ze))+(Xpp/(q*b**(n+2))-D(r*e*e)/n)*ze
ok('boundary term in E',ze*Lz-(-n*zt**2*D(C*(n-1+u+w))+b*r*e**2*zt.diff(b)**2-D(b*r*e**2*zt*zt.diff(b))))
# Reissner-Nordstrom, n=2, horizon at b=1: v_B<c_s when 2<xi<3, and the bound holds there
xi=sp.symbols('xi',positive=True); q2=3*xi/(4+xi); v2=(3-q2)/4
ok('RN xi',4*q2/(3-q2)-xi); ok('RN v_B=c_s at xi=2',v2.subs(xi,2)-sp.Rational(1,2))
assert all(sp.Rational(3,4)*sp.exp(-2*x/(3-x))<v2.subs(xi,x)<sp.Rational(1,2) for x in [2+sp.Rational(k,50) for k in range(1,50)]); print('ok  RN between 2 and 3')
