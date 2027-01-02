"""Exact D448 Clifford and source coefficient calibration (not the hard amplitude)."""
import sympy as s

I=s.eye(2)
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-s.I],[s.I,0]])
Z=s.diag(1,-1)

def kp(*a):
    return s.kronecker_product(*a)

def clifford():
    g=[]
    for j in range(5):
        for p in (X,Y):
            g.append(kp(*([Z]*j+[p]+[I]*(4-j))))
    g[0]=s.I*g[0]
    Id=s.eye(32)
    G11=Id
    for a in g:
        G11=G11*a
    D0=g[0]*G11
    D2=g[0]*g[1]*g[2]
    D4=g[0]*g[1]*g[2]*g[3]*g[4]*G11
    P=D0*D4
    D234=g[0]*g[3]*g[4]
    assert P==g[1]*g[2]*g[3]*g[4] and D234==-D2*P
    for a in (D0,D2,D4,P):
        assert a*a==Id
    assert D0*D2+D2*D0==s.zeros(32)
    for f in (s.Rational(0),s.Rational(1,5),s.Rational(2,3),s.Rational(1),s.Rational(3,2)):
        u=f*f
        # The finite-flux projector from the two magnetic rotation planes.
        F=(D4+f*(D2+D234)+u*D0)/(1+u)
        from_exp=(Id+f*g[1]*g[2]*G11)*(Id+f*g[3]*g[4]*G11)*D4/(1+u)
        assert F==from_exp
        assert F*F==Id and F*P==P*F
        S=(Id+F)/2
        Splus=S*(Id+P)/2
        Sminus=S*(Id-P)/2
        assert s.trace(Splus)==8 and s.trace(Sminus)==8
        assert Splus*D0*Splus==Splus
        assert Sminus*D0*Sminus==(u-1)/(1+u)*Sminus
        for i in range(1,5):
            K=g[0]*g[i]
            A=Sminus*K*Splus
            assert A.H*A==Splus/(1+u) and A*A.H==Sminus/(1+u)
    print("PASS exact 32x32 Clifford projection, central eigenvalues and momentum overlaps at five rational fluxes")

def source_series():
    u=s.symbols("u", nonnegative=True)
    t,a,h,gamma=s.symbols("t a h gamma")
    p=s.symbols("p")
    # Rescale t=a*u.  First relative order of exponent, analytic prefactor and fluctuation.
    assert s.series(a*u/(1+u),u,0,3).removeO()==a*u-a*u*u
    family=s.exp(t)*(1+(-t*t+h*t+gamma)/a)
    co=s.series(family,t,0,13).removeO().expand()
    for n in range(2,13):
        row=s.expand(s.factorial(n)*co.coeff(t,n))
        assert s.simplify(row-(1+(-n*(n-1)+h*n+gamma)/a))==0
        base=1+(-2+2*h+gamma)/a
        z=s.symbols("z")
        rel=s.series((row/base).subs(a,1/z),z,0,2).removeO()
        assert s.simplify(rel-(1+z*(-(n-2)*(n-3)+(h-4)*(n-2))))==0

    # Exact dispersion expansion and two distinct moving normalization choices.
    e0=(1-u)/(1+u)
    E=(-u+s.sqrt(1+(1+u)*p*p))/(1+u)
    assert s.simplify(s.series(E,p,0,6).removeO()-(e0+p*p/2-(1+u)*p**4/8))==0
    q0=s.simplify(e0+1)
    fixed=s.series((2/(1+s.sqrt(1+(1+u)*p*p)))**4,p,0,4).removeO()
    moving=s.series((1+(1+u)*p*p)**-2,p,0,4).removeO()
    assert s.simplify(fixed-(1-(1+u)*p*p))==0
    assert s.simplify(moving-(1-2*(1+u)*p*p))==0
    # Four-dimensional standard Gaussian radial moments.
    def radial_moment(j):
        return 2**j*s.gamma(2+j)/s.gamma(2)
    assert radial_moment(1)==4 and radial_moment(2)==24
    coeff_fixed=radial_moment(2)/8-radial_moment(1)
    coeff_moving=radial_moment(2)/8-2*radial_moment(1)
    assert coeff_fixed==-1 and coeff_moving==-5
    for gamma_value, expected_abs in ((2*coeff_fixed,4),(2*coeff_moving,-4)):
        c=lambda n: -n*(n-1)+4*n+gamma_value
        assert c(2)==expected_abs
        assert c(3)-c(2)==0 and c(4)-c(2)==-2
    f=s.symbols("f")
    assert s.series(s.atan(f)**2,f,0,6).removeO()==f**2-s.Rational(2,3)*f**4
    assert s.series(f**2/(1+f*f),f,0,6).removeO()==f**2-f**4
    # SWY physical/canonical relation and leading flux exponent.
    y,alpha=s.symbols("y alpha",positive=True)
    gs=16*s.pi**s.Rational(5,2)*alpha**2/y
    gym=s.sqrt(2*s.pi/y)
    j=2**(-s.Rational(3,2))*s.pi**(-s.Rational(3,4))*s.sqrt(gs)*(s.Rational(1,2))*4*f/(2*s.pi*alpha*gym)
    assert s.simplify(j-f/s.pi)==0
    gaussian_a=1/(16*s.pi**3*y)
    assert s.simplify(j*j/(4*gaussian_a)-4*s.pi*y*f*f)==0
    # Green-Gutperle derivative, treating charge mode q as independent.
    k,q=s.symbols("k q",positive=True)
    H1=4*s.pi*y*q
    D1=s.I*(y*(s.diff(H1,y)/(2*s.I)+2*s.pi*s.I*k*H1))+H1/2
    assert s.simplify(D1-(4*s.pi*y-8*s.pi**2*k*y*y)*q)==0
    print("PASS exact Gaussian source rows through n=12, both particle frames, angle and canonical normalization, known modular derivative")

if __name__=="__main__":
    clifford()
    source_series()

