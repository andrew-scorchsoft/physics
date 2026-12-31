import sympy as s
import mpmath as m
# R: fully symbolic external coordinates.
a,b,c,x,z,y,d,q=s.symbols('a b c x z y d q')
F=lambda r:(r-x)*(r-z)*(r-y)**4/(r-d)**2
E=lambda q,c: 1/((d-y)**2*(q-c))-1/((d-c)*(q-y)**2)
P=lambda a,c:s.diff(F(a),a)*E(a,c)+2*F(a)*s.diff(E(q,c),q).subs(q,a)
dis=s.factor(P(a,c)-P(c,a))
assert s.factor(s.diff(dis,a,c))==0
print('R general rational cross derivative: zero')
# NS: y=0 by translation; arbitrary cubic factor of F.
al,be=s.symbols('al be')
E=1/(al**2*(be-c))-1/(be**2*(al-c))
E0=E.subs({al:a,be:b})
Ea=s.diff(E,al).subs({al:a,be:b}); Eb=s.diff(E,be).subs({al:a,be:b})
Eab=s.diff(E,al,be).subs({al:a,be:b})
for i in range(4,8):
 for j in range(i,8):
  G=(a**i*b**j+(a**j*b**i if i!=j else 0))/(a-b)**3
  expr=s.factor(s.diff(G,a,b)*E0+2*s.diff(G,a)*Eb+2*s.diff(G,b)*Ea+4*G*Eab)
  assert s.factor(s.diff(s.factor(expr-expr.xreplace({a:c,c:a})),a,c))==0
print('NS ten exact symmetric polynomial product fixtures: zero')
# Nonzero crossed changes, independently using original D373 determinant
# factors for R. No import of D373 test side effects; common spin factor omitted.
m.mp.dps=50
x,u,v,t=map(m.mpf,('0','1','2','3'))
z=m.mpc('.3','.7'); y=m.conj(z)
def phi(ps):return m.fprod((a-b)**(-q*r) for i,(a,q) in enumerate(ps) for b,r in ps[i+1:])
def bc(a,cs):
 return m.det(m.matrix([[(a-r)**-1 for r in cs],[1]*4,cs,[r*r for r in cs]]))
def primitive(dual,a,c):
 ps=[(x,-1),(u,m.mpf('.5') if dual==u else m.mpf('-.5')),(v,m.mpf('.5') if dual==v else m.mpf('-.5')),(t,m.mpf('-.5')),(z,m.mpf('-.5')),(y,-2)]
 def k(e):
  aa=a+e; eta=a+2*e
  E=(dual-y)**-2*(eta-c)**-1-(dual-c)**-1*(eta-y)**-2
  return phi(ps+[(aa,2)])*bc(aa,[u,v,t,x])*E
 return m.diff(k,0)/16
a0,a1,c0,c1=map(m.mpf,('4','4.5','6','7'))
for d in (u,v):
 cross_c=primitive(d,a1,c1)-primitive(d,a1,c0)-primitive(d,a0,c1)+primitive(d,a0,c0)
 cross_a=primitive(d,c1,a1)-primitive(d,c1,a0)-primitive(d,c0,a1)+primitive(d,c0,a0)
 assert abs(cross_c)>m.mpf('1e-20') and abs(cross_c-cross_a)<m.mpf('1e-40')*max(1,abs(cross_c))
 print('R actual determinant crossed changes (spin stripped)',d,m.nstr(cross_c,16))
