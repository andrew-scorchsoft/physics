# verify new variables: a, n, m system symbolically
from sympy import *
v,y,z,J=symbols('v y z J')
q=sqrt(1-2*v); a=(1+y-v)/q; n=(v+y)/q; g=(v+y)/q**2
R4=4*v+2*y-7*v**2-2*v*y+y**2
Jd=-((1+2*y)*J**2+(1+2*y)*J*z+(4*y**2+4*v*y+y+2*v-2*v**2)*J+(y+z)*R4)/((v+y)*(1-2*v))
D=lambda f:q*(diff(f,v)*(z-v)+diff(f,y)*(2*y-(y+z)*g)+diff(f,J)*Jd)
m=n*(a**2-1-2*a*n)/q-a*n*J/q**2
K=m/n**2
print(simplify(D(a)-(a**2-1-2*n**2)), simplify(D(n)-(a**2-1-2*n**2+z-v)), simplify(y-(a**2-n**2-1)/2))
print(simplify(D(m)-n**2/a*((a**2-n**2)*K**2+(1-2*n**2)*K+2)))
print(simplify(q-(a-n)))
