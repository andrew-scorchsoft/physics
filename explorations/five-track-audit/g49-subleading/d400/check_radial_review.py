import itertools
import sympy as s
import mpmath as mp
x,Y,t = s.symbols('x Y t', real=True)
a,b,c,d = s.symbols('a b c d', real=True)
G=s.Matrix([[1,x],[x,x*x+Y*Y]])/Y
J=s.Matrix([[0,-1],[1,0]])
n=s.Matrix([a,b]); w=s.Matrix([c,d])
A=t*n*n.T+J*w*w.T*J.T/t
assert s.simplify(G.det())==1
assert s.simplify(A.det()-(a*c+b*d)**2)==0
E=(t*(n.T*G*n)[0]+(w.T*G.inv()*w)[0]/t)
assert s.simplify(E-s.trace(G*A))==0
for vals in [(1,0,2,0,3),(1,2,3,1,2),(-2,1,-1,3,s.Rational(2,3))]:
    av,bv,cv,dv,tv=vals
    k=av*cv+bv*dv
    m=A.subs({a:av,b:bv,c:cv,d:dv,t:tv})
    gstar=k*m.inv()
    assert s.simplify(gstar.det())==1
    assert s.simplify(s.trace(gstar*m))==2*k
    assert gstar[0,0]>0
mp.mp.dps=35
for k,y in [(1,2),(2,1.3),(5,.75)]:
    # radial exact substitution u=cosh d-1 makes integral convergent, without overflow
    a=2*mp.pi*k*y
    res=2*mp.pi*mp.quad(lambda u:mp.exp(-a*u),[0,mp.inf])
    assert abs(res-1/(k*y))<mp.mpf('1e-14')
# Cauchy equality lattice normal: both products positive, non-axis resonance finite.
for k in range(1,6):
    for n1,n2,w1,w2 in itertools.product(range(-k,k+1),repeat=4):
        if n1*w1+n2*w2==k and n1*n2*w1*w2>0:
            assert n1*w1>0 and n2*w2>0 and k>=2
# Laplacian source normalisation, y^-1/2 gives a sqrt(y) term
y,alpha=s.symbols('y alpha',positive=True)
F=s.exp(-alpha*y)/s.sqrt(y)
assert s.simplify(s.exp(alpha*y)*y*y*(s.diff(F,y,2)-alpha**2*F)-alpha*s.sqrt(y)-s.Rational(3,4)/s.sqrt(y))==0
print('Independent shape trace, exact hyperbolic integral, minimum and half-order normalisation pass.')
