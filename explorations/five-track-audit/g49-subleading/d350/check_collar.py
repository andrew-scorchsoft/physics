#!/usr/bin/env python3
import sympy as s
import mpmath as m
u,v,z,R,e,d=s.symbols('u v z R e d', nonzero=True)
F=(z+u)/(z*u*(z-u))
assert s.simplify(s.diff((s.log(-u)-2*s.log(z-u))/z,u)-F)==0
P=1/(u-v)
# Primitive endpoint evaluation, v collision removed.
assert s.simplify((P.subs(v,u-d)-0)+(P.subs(v,0)-P.subs(v,u+d))-2/d-1/u)==0
assert s.simplify(P.subs(v,u-d)-P.subs(v,-R)+P.subs(v,-e)-P.subs(v,u+d)-2/d+1/(u+R)+1/(-e-u))==0
m.mp.dps=30
for sign in [1,-1]:
 for D in [m.mpf('0.3'),m.mpf(1),m.mpf(3)]:
  def ang(phi):
   z=m.exp(1j*sign*phi)
   return 1j*sign*(m.log(D)-2j*sign*phi)
  target=m.pi**2+1j*sign*m.pi*m.log(D)
  assert abs(m.quad(ang,[0,m.pi])-target)<m.mpf('1e-25')
  R=m.mpf('1e7');e=D/R
  def exact(phi):
   zz=m.exp(1j*sign*phi)
   return 1j*sign*(m.log(e)-2*m.log(zz+e)-m.log(R)+2*m.log(zz+R))
  assert abs(m.quad(exact,[0,m.pi])-target)<m.mpf('1e-5')
print('Endpoint primitives, rectangular overlap warning and both oriented angular limits pass.')
