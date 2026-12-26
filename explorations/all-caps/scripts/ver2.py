from sympy import *
v,y,z,k,k0,dv,dy=symbols('v y z k k0 dv dy')
E=1/(1-2*v);w=y+z;g=(v+y)*E;q=sqrt(1-2*v)
F=[z-v,2*y-w*g,2*z-k*w*g]
def D(f): return diff(f,v)*F[0]+diff(f,y)*F[1]+diff(f,z)*F[2]
dz=k*dy
L=lambda f:diff(f,v)*dv+diff(f,y)*dy+diff(f,z)*dz
ddv=L(F[0]);ddy=L(F[1])
X=g+dy/dv
lhs=D(g)+ddy/dv-dy*ddv/dv**2
rhs=-g**2-(4*v+2*y)*E+X*(3-g-w*E)+k*X*(g-X)
print('X=g+dy/dv solves the mode equation (any k):',simplify(lhs-rhs))
# da = X dv/q
a=(1+y-v)/q
print(simplify(L(a)-X*dv/q))
# D-condition
A,n,K,m,zz=symbols('a n K m z')
R=(1/A)*((A**2-n**2)*m**2/n**2+(1-2*n**2)*m+2*n**2); P=A**2-1-2*n**2
b=A**2-1
S=diff(R,n)-R*diff(P,n)/P
T=2*b+2*n**2*(1-b)*K-K**2*(A**2*b-4*A**2*n**2+2*n**4)
print(simplify(S.subs(m,K*n**2)-2*n/(A*P)*T))
# fixed point eigenvalues of p=s eps
s=symbols('s',positive=True)
print('fixed pt'); vv=symbols('vv')
G=(vv+s*vv)/(1-2*vv); sol=solve(2-(1+1/s)*s*G,vv); print(sol)
f=Matrix([z-v,2*z-(1+1/s)*z*(1+s)*0+0]) if 0 else None
zz=z; g2=(v+s*z)/(1-2*v); f=Matrix([z-v,2*z-(1/s)*(1+s)*z*g2]); M=f.jacobian([v,z]).subs({z:v}).subs(v,sol[0]); M=simplify(M); print(factor(M.trace()),factor(M.det()),factor(M.trace()**2-4*M.det()))
