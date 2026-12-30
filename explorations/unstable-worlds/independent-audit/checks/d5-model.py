"""5D SU(3)-singlet reduction on the flag, l_P=1, kappa5^2=1 (reference internal volume pi^3/2).
Fields x=(u1,u2,u3,z), a_i=alpha_i^2=exp(u_i); G_int=g1 j2j3+g2 j1j3+g3 j1j2,
g=(16pi n1+z, 16pi n2+z, z).  L = R/2 - 1/2 Gij dx dx - V - sigma*delta."""
import sympy as sp
u1,u2,u3,z,n1,n2=sp.symbols('u1 u2 u3 z n1 n2',real=True)
X=(u1,u2,u3,z)
a1,a2,a3=[sp.exp(u) for u in (u1,u2,u3)]
P=a1*a2*a3
R6=2*((a1**2-a2**2-a3**2+6*a2*a3)+(a2**2-a1**2-a3**2+6*a1*a3)+(a3**2-a1**2-a2**2+6*a1*a2))/P
g1,g2,g3=16*sp.pi*n1+z,16*sp.pi*n2+z,z
G2=(g1/(a2*a3))**2+(g2/(a1*a3))**2+(g3/(a1*a2))**2
V=sp.exp(-sp.Rational(2,3)*(u1+u2+u3))*(-R6/2+G2/4)
sig=8*sp.pi*a1*sp.exp(-sp.Rational(4,3)*(u1+u2+u3))
K=sp.zeros(4)
for i in range(3):
    for j in range(3): K[i,j]=sp.Rational(1,3)+(sp.Rational(1,2) if i==j else 0)
K[3,3]=1/(8*P)
