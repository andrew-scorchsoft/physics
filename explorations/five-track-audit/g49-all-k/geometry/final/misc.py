import numpy as np, sympy as sp
# generic exponents
k=sp.symbols('k')
print(sp.expand(8*k**2+4*(k-1)-6*k+1-5*k**2+8*k), sp.expand(sp.Rational(9,2)*k**2+2*(k-1)+1), sp.expand(-sp.Rational(9,2)*k**2+8*k**2+2*k-2-2*k**2-2*k+2))
# opposite sign zero
E12=np.array([[0,1],[0,0.]]);s3=np.diag([1.,-1]);B1=s3/2;B2=E12;I=np.array([1,0.]);J=np.array([0,1.])
c=lambda a:a@a.T-a.T@a
print(c(B1)+c(B2)-np.outer(I,I)+np.outer(J,J), B1@B2-B2@B1-np.outer(I,J))
# Carron cover: n=4 points 0,.1,1,1.001
v=np.array([0,.1,1,1.001]);v=v-v.mean();n=4;N=np.linalg.norm(v)
D=np.abs(v[:,None]-v[None])/N;print(np.round(D,4),'sep const',(2/(n*(n-1)))**.5)
