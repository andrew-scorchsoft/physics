from sympy import *
v,y=symbols('v y')
# solve PDE order by order: b_L(v,y)=l1+l2, Z=3v+z2 ; homogeneous polys. '=(Z-v)d_v+(2y-(y+Z)g)d_y
for s in [Integer(1),Rational(1,3),Rational(1,10),Rational(7,10)]:
    k0=1/s;eps=symbols('e')
    c=symbols('c0:6');Z=3*v+c[0]*v**2+c[1]*v*y+c[2]*y**2; b=3*s*(3*v+y)+c[3]*v**2+c[4]*v*y+c[5]*y**2
    E=1/(1-2*v);g=(v+y)*E;w=y+Z;G=g**2+(4*v+2*y)*E
    F=lambda f:(Z-v)*diff(f,v)+(2*y-w*g)*diff(f,y)
    e1=F(Z)-2*Z+k0*w*g; e2=F(b)*w+w**2*G-b*w*(5-2*g-w*E)+k0*b**2
    def hom(e,n): return expand(cancel(series(e.subs({v:eps*v,y:eps*y},simultaneous=True),eps,0,n+1).removeO().coeff(eps,n)))
    p1=hom(e1,2);p2=hom(e2,3);sol=solve(Poly(p1,v,y).coeffs()+Poly(p2,v,y).coeffs(),c,dict=True)[0]
    b=b.subs(sol);Z=Z.subs(sol);w=y+Z;assert simplify(hom(e2.subs(sol),2))==0
    Sb=-G-b*E+k0*b**2/w**2-diff(b,v)+g*diff(b,y)
    r,t=symbols('r t',positive=True)
    lead=series(simplify(Sb.subs({v:r/3,y:t*r})),r,0,2).removeO()  # order-r^2 shifts in v,y affect only O(r^2) since order0 const
    print(s,factor(simplify(lead)),'match',simplify(lead+Rational(2,15)*(1+15*s-9*(1-s)*t)*r)==0)
