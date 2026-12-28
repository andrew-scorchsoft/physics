"""Referee 3: matter with a trace, and the field equation from fixed V4.  Exact, about a second.  Run: python referee-3-trace.py"""
import sympy as sp
R,r,t,G,T00,T,X,L0,lt,Rs=sp.symbols('R r t G T00 T X Lambda0 lt R_s'); pi=sp.pi
I_F=2*sp.integrate(sp.integrate(4*pi*r**2*((R-t)**2-r**2),(r,0,R-t)),(t,0,R))
K=2*pi*T00*sp.integrate(4*pi*r**2*(R**2-r**2)/(2*R),(r,0,R))
Q4=K-pi/(2*R**2)*I_F*T
print('int_D F =',sp.factor(I_F),';  -dA/4G at fixed V4, uniform source =',sp.factor(Q4),' = (8 pi^2 R^4/15)(T00 - T/6):',sp.simplify(Q4-sp.Rational(8,15)*pi**2*R**4*(T00-T/6))==0)
# geometry side: dA|V3 = -4 pi R^4 G00/15 ;  8R dV3-12 dV4 = -R_s int F
R00=sp.symbols('R00'); G00=R00+Rs/2
dA4=-4*pi*R**4*G00/15+(1/(4*R**2))*(-Rs*I_F)
print('dA at fixed V4 + 4 pi R^4 (R00/15+2R_s/45) =',sp.simplify(dA4+4*pi*R**4*(R00/15+2*Rs/45)))
# all directions: G_ab - R_s g_ab/6 + lt g_ab = 8 pi G (T_ab - X g_ab... sign: T00 + X <-> T_ab - X g_ab)
# trace-free part + Bianchi + conservation: R_s = 4 Lambda0 - 8 pi G T
sol=sp.solve(sp.Eq((-Rs-4*Rs/6+4*lt).subs(Rs,4*L0-8*pi*G*T),8*pi*G*(T-4*X)),lt)[0]
print('reference curvature needed at fixed V4: lt =',sp.expand(sol)); print('   as MSS curvature lambda = 3 lt/5 =',sp.expand(3*sol/5))
# minimally coupled scalar: both rules on one exact solution, phi = t (one ball, l=0) : T_ab=diag(1,1,1,1)/2, trace 1
f=lambda e:sp.integrate(sp.integrate(e*4*pi*r**2,(t,-(R-r),R-r)),(r,0,R))
Kvac=lambda phi: 2*pi*sp.integrate(4*pi*r**2*((R**2-r**2)/(2*R)*sp.Rational(1,2)*(sp.diff(phi,t)**2+sp.diff(phi,r)**2)).subs(t,0),(r,0,R))+pi/R*sp.integrate(4*pi*r**2*(phi**2).subs(t,0),(r,0,R))
for phi in (t,t**2+r**2/3,sp.Integer(1)):
    p=sp.sympify(phi); Tt=sp.diff(p,t)**2-sp.diff(p,r)**2      # trace = -(d phi)^2
    KT=2*pi*sp.integrate(4*pi*r**2*((R**2-r**2)/(2*R)*sp.Rational(1,2)*(sp.diff(p,t)**2+sp.diff(p,r)**2)).subs(t,0),(r,0,R))
    FT=2*sp.integrate(sp.integrate(((R-t)**2-r**2)*Tt*4*pi*r**2,(t,0,R-r)),(r,0,R))
    q3=KT-Kvac(p); q4=KT-pi/(2*R**2)*FT-Kvac(p)
    print('minimal scalar',p,': Q3-K_vac =',sp.factor(sp.simplify(q3)),' Q4-K_vac =',sp.factor(sp.simplify(q4)),' check Q4 against -(2pi/R^2) int_D phi^2:',sp.simplify(q4+2*pi/R**2*f(p**2)))
