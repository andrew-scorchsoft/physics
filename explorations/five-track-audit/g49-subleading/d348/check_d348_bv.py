"""D348 author checks: marked Gaussian derivative and exact radial shell bounds.
No superstring vertex or global cycle is computed here.
"""
import sympy as S
import mpmath as m

p,q=S.symbols('p q', real=True)
K=S.Matrix([[3+p,q],[q,4+p*q]])
J=S.Matrix([1+p,2+q])
I0=p*q
I=I0-(J.T*K.inv()*J)[0]/2+S.log(K.det())/2
for z in (p,q):
    exact=S.diff(I,z)
    expanded=S.diff(I0,z)-(J.diff(z).T*K.inv()*J)[0]+(J.T*K.inv()*K.diff(z)*K.inv()*J)[0]/2+S.trace(K.inv()*K.diff(z))/2
    assert S.simplify(exact-expanded)==0
assert S.simplify(S.diff(I,p,q)-S.diff(I,q,p))==0
# Source-labelled Gaussian cross-check; determinant alone does not reproduce a source insertion.
assert S.simplify(S.diff(I,p,q)-S.diff(S.log(K.det())/2,p,q))!=0
print('Marked Gaussian derivative and non-determinant cross term pass')

m.mp.dps=45
# Density and moment check on independent positive variables r,Z.
for n,p,j in [(0,0,0),(0,1,1),(1,2,4),(2,3,4)]:
    er=m.quad(lambda r: 2*r**(2+2*n+p-j)*m.exp(-r*r)/m.gamma(n+m.mpf(3)/2),[0,1,m.inf])
    ez=m.quad(lambda z:z**(2+j)*m.exp(-z)/2,[0,1,m.inf])
    rhs=m.gamma(j+3)*m.gamma(n+m.mpf(3+p-j)/2)/(2*m.gamma(n+m.mpf(3)/2))
    assert abs(er*ez/rhs-1)<m.mpf('1e-28')
print('Normalised exact moments pass')
# Integrate fixed h shell h in [1,2], with a absorbed into h normalization.
# H=x/t, then shell rescales to the precise power t^(3+2n+p-j).
# Integrate Z first, on a finite numerical extent; exponential tail negligible.
for n,p,j in [(0,0,1),(0,1,4),(0,1,5),(2,3,12)]:
    exponent=3+2*n+p-j
    # coefficient integral in x over [1,2] with exact limiting power.
    k=j-4-2*n-p
    xcoef=m.log(2) if k==-1 else (m.mpf(2)**(k+1)-1)/(k+1)
    limit=m.gamma(6+2*n+p)*xcoef/m.gamma(n+m.mpf(3)/2)
    def actual(t):
        return m.quad(lambda x:x**k*m.quad(lambda z:z**(5+2*n+p)*m.exp(-z-(z*t/x)**2),[0,1,20,100]),[1,2])/m.gamma(n+m.mpf(3)/2)
    small=m.mpf('0.0001')
    A=actual(small)
    # Error bound |e^-u -1|≤u, analytically integrated with x^-2≤1.
    bound=small**2*m.gamma(8+2*n+p)*xcoef/m.gamma(n+m.mpf(3)/2)
    assert 0<=limit-A<=bound*(1+m.mpf('1e-20'))
    print('shell power',exponent,'relative discrepancy',m.nstr(1-A/limit,8))

# Multi-insertion identity across a range of photon multiplicities, number of charged vertices.
for n in range(3):
    for k in range(1,5):
        for p in range(k,9):
            for j in range(13):
                nu=p+j-2*k
                shell=nu+3+2*n+p-j
                assert shell==3+2*n+2*(p-k)>=3
print('Exact charged-disk product shell exponents pass')

# SWY real body Hessian (suppressed constant rescalings), aligned radial frame.
u,v,c=S.symbols('u v c', positive=True)
Y=S.Matrix(S.symbols('y0:4', real=True))
X=S.Matrix(S.symbols('x0:6', real=True))
rho=(Y.T*Y)[0]; h=(X.T*X)[0]
U=h*rho+c*rho**2
Hess=S.hessian(U,list(Y)+list(X))
assert Hess[:4,:4]==(2*h+4*c*rho)*S.eye(4)+8*c*Y*Y.T
assert Hess[4:,4:]==2*rho*S.eye(6)
assert Hess[4:,:4]==4*X*Y.T
subs={Y[0]:u,Y[1]:0,Y[2]:0,Y[3]:0,X[0]:v,**{X[k]:0 for k in range(1,6)}}
hr=S.Matrix([[Hess[i,j].subs(subs) for j in (0,4)]for i in (0,4)])
assert S.factor(hr.det())==12*u**2*(2*c*u**2-v**2)
assert hr.det().subs({u:1,c:1,v:S.sqrt(2)})==0
assert hr.det().subs({u:1,c:1,v:2})<0
# Four flavour blocks saturate polynomially, regardless of the mu-mu block.
w1,w2,b1,b2=S.symbols('w1 w2 wb1 wb2')
B2=S.Matrix([[w1,-b2],[w2,b1]])
B=S.diag(B2,B2,B2,B2)
assert S.simplify(B.det()-(w1*b1+w2*b2)**4)==0
# Small block direct Pfaffian demonstrates no C for all lambda saturation.
z=S.symbols('z')
A=S.zeros(4); A[:2,2:]=B2;A[2:,:2]=-B2.T; A[2,3]=z;A[3,2]=-z
pf=A[0,1]*A[2,3]-A[0,2]*A[1,3]+A[0,3]*A[1,2]
assert S.simplify(pf+B2.det())==0
print('Actual SWY closing Hessians and polynomial lifted saturation pass')
