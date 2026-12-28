import sympy as sp
r,th,p,c=sp.symbols('r theta p c');M,q,B=sp.Rational(1),sp.Rational(3,2),None
for q,B in((sp.Rational(3,2),sp.Rational(1,2)),(sp.Rational(1),sp.Rational(2)),(sp.Rational(1),sp.Rational(1))):
    a1=2*(q**2-B**2)/(1+2*B);a2=-B**2-a1*B;F=1+a1/r+a2/r**2;O=1+1/r+q**2/r**2
    R=r*O;f=F/O;D=lambda y:sp.diff(y,r)/O   # d/dl
    # sectional curvatures of dl^2+R^2 dOmega+f^2 dchi^2
    K=[-D(D(R))/R,(1-D(R)**2)/R**2,-D(D(f))/f,-D(R)*D(f)/(R*f)]
    scal=2*(2*K[0]+K[1]+K[2]+2*K[3]);e=sp.Rational(1,10**4)
    vals=[[float(k.subs(r,B+x)) for k in K] for x in(e,e/10,e/100)]
    print('q=%s rB=%s E=%s'%(q,B,(1+a1)/2),'scalar=',sp.simplify(scal)); [print('   sectional curvatures at r-rB=%g:'%x,v) for x,v in zip((1e-4,1e-5,1e-6),vals)]
