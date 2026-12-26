import sympy as sp,pickle
from sympy import *
E={i:sp.sympify(v[1],evaluate=True) if 0 else sp.S(eval(v[1])) for i,v in pickle.load(open('eqs.pkl','rb')).items()}
l,x,k=symbols('l x k');b=exp(l)
F=lambda s:Function(s)(l)
f,q,A,ph,al,ch,a,p=map(F,('f','q','A','ph','al','ch','a','p'));U0,U1,Z0,Z1=symbols('U0 U1 Z0 Z1')
c=cos(k*x)
C=expand((E['(1, 1)']*q**2*f+E['(0, 0)']*b**2/f-2*E['(2, 2)']*b**2)/c/(q**2*f))
u,w,J,kap,cc,at,pt=symbols('u w J kap cc at pt');dphi,V1,lz=symbols('dphi V1 lz')
al0,ch0,p0,al1,ch1,p1,dat=symbols('al0 ch0 p0 al1 ch1 p1 dat')
# substitutions: q'=u q, f'=-J f, f''=-(J'f - J^2 f), J'=J(3-w-u+J)
sub=[(diff(f,l,2),-f*(J*(3-w-u+J)-J**2)),(diff(f,l),-J*f),(diff(q,l),u*q),
 (diff(al,l),al1),(diff(ch,l),ch1),(diff(p,l),p1),(al,al0),(ch,ch0),(p,p0)]
print(C.atoms(Derivative))
C=C.subs(sub)
# gauge: Z A'^2 b^2 q^2 = wJ q^2 f ; Z A' a' b^2 /f = -J*dat/cc ; U0 from BG(2,2): U0/2 = -wJ q^2 f/4 +q^2 f(-3+u-J)
dA,da=symbols('dA da')
C=C.subs([(diff(A,l),dA),(diff(a,l),da)])
C=expand(C).subs(Z1*dA**2,Symbol('ZZ')*Z0*dA**2)
C=expand(C.subs(Z0*dA**2,w*J*f/b**2)).subs(da,-J*dat/cc*f/(b**2*Z0*dA))
C=expand(C).subs(Z0*dA**2,w*J*f/b**2)
C=C.subs(U0,2*q**2*f*(-3+u-J-w*J/4))
C=simplify(expand(C).subs(Symbol('ZZ'),lz))
C=expand(C).subs(U1,(V1+lz*w*J/2)*q**2*f)
C=expand(simplify(C)).subs(k**2*exp(2*l),kap*q**2*f)
print(collect(simplify(expand(C)),[al0,ch0,al1,ch1,p0,p1]))
