"""Check the polynomial P(s2) printed in dark.tex for p1,p2 and derive the correct one."""
from points import *
import sympy as sp
f=lambda x,y:[Sig(x,y)*1e3,rho1(x,y)-1]
s,t=sp.symbols('s t'); a=t/s; b=1/s
e1=a+b+1;e2=a*b+a+b;e3=a*b
S=-(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-sp.Rational(4,9)*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
R=sp.Poly(sp.rem(sp.expand(sp.numer(sp.together(S))),t**2-1+6*s-s**2,t),t); A,B=R.coeff_monomial(t),R.coeff_monomial(1)
fl=sp.factor_list(sp.expand(A**2*(1-6*s+s**2)-B**2)); print('factors of Sigma on s1=s2/sqrt(1-6s2+s2^2):',fl)
cp=[-2584,-19752,8689,-459612,3496182,-459612,8689,-19752,-2584]
for g in ((2.87736,6.65331),(3.55091,6.34568)):
    x,y=mp.findroot(f,g); print('p:',mp.nstr(x,25),mp.nstr(y,25),'s1 relation',mp.nstr(y/mp.sqrt(1-6*y+y*y)-x,3),'n12',mp.nstr(n12(x,y),25),'P_paper(s2)',mp.nstr(mp.polyval(cp,y),6))
    for p,_ in fl[1]:
        v=mp.polyval([int(c) for c in sp.Poly(p,s).all_coeffs()],y)
        if abs(v)<1e-15: print('   root of degree',sp.degree(p,s),p, ' irreducible over Q -> s2 irrational')
    mp.mp.dps=250
    x,y=mp.findroot(f,(x,y)); print('   prec',mp.nstr(Sig(x,y),3)); r=mp.identify and mp.findpoly(n12(x,y),8,maxcoeff=10**24,tol=mp.mpf(10)**-200)
    print('   integer relation for n12, degree<=8:',r); mp.mp.dps=40
