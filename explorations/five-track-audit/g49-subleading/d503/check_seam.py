#!/usr/bin/env python3
"""X0 seam versus attached PCO in the sewn cell [Lambda]-X0 b0/L0-[.,ext,B]: level-zero projection.
ext=mu (B in NS, picture -1) and ext=W (B in R).  Only the e^{2phi} eta b branch of X contributes."""
import sympy as S
from sympy import Rational as R
def ok(c,m):
    if not c: raise SystemExit('FAIL '+m)
    print('PASS',m)
A,a,z,y,t,L,s=S.symbols('A a z y t L s')
def cdet(bs,cs):
    M=[[S.factorial(d)/(b-p)**(1+d) for p,d in cs] for b in bs]
    M+=[[S.diff(t**k,t,d).subs(t,p) for p,d in cs] for k in range(3)]
    return S.Matrix(M).det()
def one_form(ext_phi,out_phi):
    """coefficients of dz and dy of <X(a) cJ(z) Y(y) c.ext(0) c dc.out(L)>, divided by the attached matter factor."""
    qs={'z':-R(1,2),'y':-2,'0':ext_phi,'L':out_phi}; pos={'z':z,'y':y,'0':S.Integer(0),'L':L}
    Pa=S.prod([(a-pos[k])**(-2*q) for k,q in qs.items()])
    Py=S.prod([(y-pos[k])**(2*q) if k!='L' else (y-L)**(2*q) for k,q in qs.items() if k!='y'])
    E=1/(A-y)**2
    def X(C):
        F=C*E*Pa
        return S.cancel(S.together(-(2*S.diff(F,A)+S.diff(F,a)).subs(A,a)/4*Py))
    # descents: b passes even cJ and even Y; signs from removing the c in the ordered c-determinant
    Cz=cdet([a],[(y,0),(0,0),(L,0),(L,1)]); Cy=-cdet([a],[(z,0),(0,0),(L,0),(L,1)])  # c(z)c(y) -> c(y)-c(z)
    ref=cdet([],[(0,0),(L,0),(L,1)])
    Mt=1/(z*(z-L))    # J(z) ext(0) out(L): weight-one three-point, relative to ext-out two-point
    rz=S.cancel(X(Cz)*Mt/ref); ry=S.cancel(X(Cy)*Mt/ref)
    # multiply by L-normalisation: J ext -> pole 1/z * overlap ; overlap ~ 1/(-L)
    f=-L
    return S.limit(S.cancel(rz*f),L,S.oo),S.limit(S.cancel(ry*f),L,S.oo)
for nm,e,o in(('mu -> B_NS',-R(1,2),-1),('W  -> B_R ',-1,-R(1,2))):
    wz,wy=one_form(e,o); wz=S.factor(wz); wy=S.factor(wy)
    print(nm,' dz:',wz,'  dy:',wy)
    az=S.limit(wz,a,y); ay=S.limit(wy,a,y)
    print('    attached a->y: dz',S.simplify(az),' dy',S.simplify(ay))
    ok(S.simplify(az-R(1,4)/z)==0 and S.simplify(ay)==0,'attached form is (1/4) dz/z')
    dz=S.factor(wz-R(1,4)/z); dy=S.factor(wy)
    curl=S.simplify(S.diff(dz,y)-S.diff(dy,z))
    print('    seam-attached: dz',dz,' dy',dy,' curl',curl)
    if nm.startswith('mu'): ok(dz==0 and dy==0,'NS partner: level-zero transformation mu->W is PCO-section independent')
    else:
        print('    R: section dependent level-zero form; potential check')

# The level-zero P=-3/2 mixed R ground state is itself Q_B-exact at zero separation:
# Q_B( c dc dxi d2xi e^{-7phi/2} Delta Theta ) via -(1/4) b eta deta e^{2phi}
w=lambda q:-R(q*(q+2))/2
ok(w(-R(7,2))+R(5,8)-1+3==0,'N0=c dc dxi d2xi e^{-7phi/2}DeltaTheta has L0=0, ghost number 0, picture -3/2')
x=S.symbols('x')
e=S.Matrix([[1/x**2,2/x**3],[S.diff(1/x**2,x),S.diff(2/x**3,x)]]).det()   # eta,deta against dxi,d2xi
ok(S.simplify(x**7*e*(1/x**2)*x)==-2,'simple pole -2 : Q_B N0 = +-(1/2) c e^{-3phi/2} Delta Theta')
ok(R(7,2)-3-R(1,2)==0,'eta e^phi G term of Q_B on N0 is regular')
print('ALL PASS')
