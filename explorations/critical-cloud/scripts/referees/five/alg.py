from sympy import *
v,u,w=symbols('v u w',positive=True);U=Function('U')(v);c=Function('c')(v)
dU=U*(3-v-U)/(v*(U-1))
B0=U*(2*U-v)/(U-1)
beta=B0+c*(U-u)
N=lambda B:B*(6-u)-4*u*v-B**2/u
I=diff(beta,v)*v*(u-1)+diff(beta,u)*u*(3-v-u)-N(beta)
cp=Symbol('cp')
r=lambda e:e.subs(diff(c,v),cp).subs(diff(U,v),dU)
B0p=r(diff(B0,v))
Up=U*(3-v-U)/1  # d/dx
L0a=-v*B0p-v*c*dU+v*cp*(U-1)-c*(3+v+U)-B0-4*v+(B0/U)**2+2*c*B0/U
rhs=w*(L0a+w*((c+B0/U)**2/(U-w)-v*cp))
print('I expansion',simplify(r(I).subs(u,U-w)-rhs))
e=Function('e')(v)
print('fence',simplify((dU.subs(U,3-v*e)+e)*-1*(2-v*e)-(3-5*e-v*e+2*v*e**2)))
