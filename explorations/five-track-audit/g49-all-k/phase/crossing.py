# R6 check: <1234> = lam_1(z1) lam_2(z2) mu_2(z3) mubar^1(z4), all in -1/2 picture; exponents from weights/charges.
from sympy import *
z1,z2,z3,z4=symbols('z1:5')
su4=lambda s1,s2:(Rational(3,4) if s1==s2 else -Rational(1,4))   # V^A V^B ; conj reps get minus
q=[(1,+1),(2,+1),(2,-1),(1,-1)]; z=[z1,z2,z3,z4]; ex={}
for i in range(4):
    for j in range(i+1,4):
        e=su4(q[i][0],q[j][0])*q[i][1]*q[j][1]-Rational(1,4)      # SU(4)_1 + bosonised phi (A.24)
        if (i,j)==(0,1): e+=-Rational(1,2)                        # S^{ad}S^{bd}, weight 1/4 each
        if (i,j)==(2,3): e+=-Rational(1,2)                        # Delta Deltabar (A.37)
        ex[i,j]=e
print("exponents",ex)
corr=prod([(z[i]-z[j])**ex[i,j] for i,j in ex])*(z1-z3)*(z1-z4)*(z3-z4)
corr=simplify(corr); print("integrand",corr, "| residues z2->z1, z2->z3:",residue(corr,z2,z1),residue(corr,z2,z3))
C,h,c1,c2,c3,m,n1n2=symbols('C h c1 c2 c3 m n')
print("I2 =",solve(Eq(-4*c1*m/(8*C*h),-n1n2/h),c1)[0]*m/n1n2,"; control I1 =",solve(Eq(-8*c1*c2/(8*C*h),2*c3**2/(2*h)),c1)[0]*c2/c3**2)
