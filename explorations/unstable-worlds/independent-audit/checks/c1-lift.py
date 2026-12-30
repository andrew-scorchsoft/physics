import sympy as sp
r=sp.sqrt(33)
lam=(9-r)*16; print(sp.simplify(lam-(144-16*r)), sp.N(lam))
H0=lambda M1,M2,J: sp.Rational(16,3)*(2*(M1**2+M2**2+M1*M2+3*M1+3*M2)-3*J*(J+1))
print('H0(8,J=1)=',H0(1,1,1),' = 4c^2 with c^2=16')
print('mass',sp.nsimplify(sp.sqrtdenest(2*(9-r)+4-2*sp.sqrt(16*(9-r)+4))))
x=sp.Rational(8,3);print('quadric',sp.simplify(2*x+4-2*sp.sqrt(16*x+4)),float(2*x+4-2*sp.sqrt(16*x+4)))
