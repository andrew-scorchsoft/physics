import sympy as sp
m,y,z=sp.symbols('m y z')
Sig=-(1-4*y)*(5-22*y)**2/9-sp.Rational(4,9)*(19-80*y)*(5-22*y)*z+12*(-15+64*y)*z**2   # a2-flag.Sigma with e1=1
Y=3*(m**2+128)*y-(m**2-4*m+103); Z=162*(m-8)*(m**2+128)*z-(m-14)*(7*m**2-88*m+346)
print('Res_m =',sp.factor(sp.resultant(Y,Z,m)));print('Sigma  =',sp.factor(Sig))
ym=(m**2-4*m+103)/(3*(m**2+128));zm=(m-14)*(7*m**2-88*m+346)/(162*(m-8)*(m**2+128))
print('disc =',sp.factor(sp.discriminant(sp.Symbol('T')**3-sp.Symbol('T')**2+ym*sp.Symbol('T')-zm,sp.Symbol('T'))))
print('y=1/3: z=',sp.solve(Sig.subs(y,sp.Rational(1,3)),z),' z(m) where y=1/3:',[zm.subs(m,r) for r in sp.solve(sp.numer(sp.together(ym-sp.Rational(1,3))),m)],'m=oo',sp.limit(zm,m,sp.oo))
print('y=15/64: z=',sp.solve(Sig.subs(y,sp.Rational(15,64)),z),[(r,sp.simplify(zm.subs(m,r)) if r!=8 else 'pole') for r in sp.solve(sp.numer(sp.together(ym-sp.Rational(15,64))),m)])
