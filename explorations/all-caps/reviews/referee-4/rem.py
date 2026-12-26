from sympy import *
R,th,s=symbols('rho theta s',positive=True);k0=1/s
def star(k,kp,O=3):
    # rho=4pi r^2 eps_c ; '=2 rho d/drho ; series for v,y,z,b
    cs=symbols('v2 v3 y2 y3 b1 b2 b3')
    v=R/3+cs[0]*R**2+cs[1]*R**3; y=th*R+cs[2]*R**2+cs[3]*R**3; z=R*(1-k*th)+k*y
    b=cs[4]*R+cs[5]*R**2+cs[6]*R**3
    E=1/(1-2*v);g=(v+y)*E;w=y+z;G=g**2+(4*v+2*y)*E
    d=lambda f:2*R*diff(f,R)
    ser=lambda e:series(e,R,0,4).removeO().expand()
    e1=ser(d(v)-z+v);e2=ser(d(y)-2*y+w*g);sol={}
    for c,e,i in [(cs[0],e1,2),(cs[2],e2,2),(cs[1],e1,3),(cs[3],e2,3)]:
        sol.update({c:simplify(solve(e.coeff(R,i).subs(sol),c)[0])})
    e3=ser((d(b)+w*G-b*(5-2*g-w*E))*w/R + kp*b**2/R).subs(sol).expand()
    sol[cs[4]]=3*(1+th)/kp
    for c,i in [(cs[5],2),(cs[6],3)]:
        sol[c]=simplify(solve(e3.coeff(R,i).subs(sol),c)[0])
    assert simplify(e3.coeff(R,1).subs(sol))==0
    return [expand(x.subs(sol)) for x in (v,y,z,b)]
v,y,z,b=star(k0,k0)
E=1/(1-2*v);g=(v+y)*E;w=y+z;G=g**2+(4*v+2*y)*E
Fz=-G-b*E+k0*b**2/w**2
# derivs in (v,y)
J=Matrix([[diff(v,th),diff(v,R)],[diff(y,th),diff(y,R)]])
bv=(diff(b,th)*J[1,1]-diff(b,R)*J[1,0])/J.det(); by=(-diff(b,th)*J[0,1]+diff(b,R)*J[0,0])/J.det()
Sb=series(simplify(Fz-bv+g*by),R,0,2).removeO()
print('S_b',factor(simplify(Sb)),' diff',simplify(Sb+Rational(2,15)*(1+15*s-9*(1-s)*th)*R))
# D for softness k, kp=k0
k=symbols('k',positive=True)
V,Y,Zz,B=star(k,k0)
t1,r2,r3,t2=symbols('t1 r2 r3 t2')
# match: theta'=theta+t1 R+t2 R^2, rho'=R+r2R^2+r3R^3
def comp(f):return series(f.subs({th:th+t1*R+t2*R**2,R:R+r2*R**2+r3*R**3},simultaneous=True),R,0,4).removeO().expand()
m1=comp(v)-V;m2=comp(y)-Y;m1=expand(m1);m2=expand(m2);so={}
so[r2]=solve(m1.coeff(R,2),r2)[0];so[t1]=simplify(solve(m2.coeff(R,2).subs(so),t1)[0])
so[r3]=simplify(solve(m1.coeff(R,3).subs(so),r3)[0]);so[t2]=simplify(solve(m2.coeff(R,3).subs(so),t2)[0])
D=expand(B-comp(b).subs(so))
for i in (1,2,3):print('D order',i,factor(simplify(D.coeff(R,i))))
D3=simplify(D.coeff(R,3));print([(kk,D3.subs({s:1,th:Rational(3,10),k:kk}).evalf(5)) for kk in (1.01,1.5,2,3,4,6)])
