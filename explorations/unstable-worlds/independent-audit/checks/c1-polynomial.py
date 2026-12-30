import sympy as sp, mpmath as mp
mp.mp.dps=30
def P(s,a=-2584,b=-19752,c=8689,d=-459612,e=3496182):
    return a*(1+s**8)+b*s*(1+s**6)+c*s**2*(1+s**4)+d*s**3*(1+s**2)+e*s**4
# derive: alpha^2 = 1/s1,1/s2,1 ; Sigma=0 and rho_S1=1, balanced min -> alpha1^2
s1,s2=sp.symbols('s1 s2',positive=True)
a1,a2,a3=1/s1,1/s2,sp.Integer(1)
q1=sp.Rational(2,3)*a1/(a2*a3)*(a2**2-5*a1**2+a3**2-6*a2*a3+12*a1*(a2+a3))
q2=sp.Rational(2,3)*a2/(a1*a3)*(a1**2-5*a2**2+a3**2-6*a1*a3+12*a2*(a1+a3))
q3=1/(3*a1*a2*a3)*(5*(a1**4+a2**4)-(12*a1**2+12*a2**2+2*a1*a2)*a1*a2-6*(2*a1**3+2*a2**3-(a1+a2)*a1*a2)*a3-6*a1*a2*a3**2+12*(a1+a2)*a3**3-5*a3**4)
F=(q1+q2+2*q3)/a3**2+q2/a2**2+q1/a1**2   # L^2 = 24/F
con=sp.numer(sp.together(q3**2-q1*q2))
r=sp.numer(sp.together(24/F*q1/(16*a1**2)-1))
print(sp.factor(r)); 
print([ (k,m) for k,m in sp.factor_list(con)[1]])
e1=a1+a2+a3;e2=a1*a2+a1*a3+a2*a3;e3=a1*a2*a3
Sig=-sp.Rational(1,9)*(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2-sp.Rational(4,9)*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
Sn=sp.numer(sp.together(Sig))
print(sp.simplify(sp.together((q3**2-q1*q2)/Sig)))
R=sp.resultant(sp.factor_list(r)[1][-1][0],sp.factor_list(Sn)[1][-1][0],s1)
print(sp.factor(R))
for nm,a in (('printed',-2584),('plus',2584)):
    print(nm,[mp.nstr(z,10) for z in mp.polyroots([a,-19752,8689,-459612,3496182,-459612,8689,-19752,a],maxsteps=500,extraprec=300)])
for v in (6.65331,6.34568): print(v,P(mp.mpf(v)),P(mp.mpf(v),a=2584), v/mp.sqrt(1-6*v+v*v))
S=sp.lambdify((s1,s2),Sig,'mpmath')
print('Sigma at KE',[S(*map(mp.mpf,x)) for x in ((2,2),(.5,1),(1,.5),(4,4))])
Sd=sp.factor(Sig.subs(s1,s2)); print('diag',Sd)
print(sp.Poly(sp.numer(sp.together(Sd)),s2).nroots())
# u values
u=sp.symbols('u')
for x,y in ((2,2),(sp.Rational(1,2),1),(1,sp.Rational(1,2)),(4,4)):
    A=[sp.Rational(1)/x,sp.Rational(1)/y,1]; t=sum(A);A=[k/t for k in A];E2=A[0]*A[1]+A[0]*A[2]+A[1]*A[2]
    print((x,y),E2, sp.solve(sp.numer(sp.together((u**2-8*u+720)/(4*(u**2+512))-E2)),u),A[0]*A[1]*A[2])
