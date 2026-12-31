"""Check the constant-gradient metric Ward identity in a regular scalar kernel.
This is a conditional consequence of ambient Lorentz and the analytic soft limit,
not an evaluation of the complete compact M5 quantum amplitude.
"""
import sympy as s
z,m2,a,b,c,T,e=s.symbols('z m2 a b c T e', real=True)
q=s.symbols('q0:4', real=True); p=s.symbols('p0:4', real=True)
# Euclidean notation; continue p² to the physical on-shell value −m².
P=s.Matrix(p); V=s.Matrix(q)
G=s.eye(4)+e*V*V.T/T
# determinant lemma / inverse Sherman-Morrison derivatives at zero slope-squared.
assert s.simplify(s.diff(G.det(),e).subs(e,0)-(V.T*V)[0]/T)==0
I=G.inv().applyfunc(lambda x:s.diff(x,e).subs(e,0))
assert all(s.simplify(x)==0 for x in I+V*V.T/T)
# arbitrary finite Taylor kernel including hard nonlocal dependence expanded at a simple pole
Z=s.symbols('Z', nonzero=True)
K=Z*(z+m2)+a*(z+m2)**2+b*(z+m2)**3+c*(z+m2)**4
pdv=s.symbols('pv');v2=s.symbols('v2')
variation=v2*K/(2*T)-pdv**2*s.diff(K,z)/T
onshell=s.simplify(variation.subs(z,-m2)/s.diff(K,z).subs(z,-m2))
assert onshell == -pdv**2/T
# polarise two independent gradients: slope bilinear from z shift.
u,w=s.symbols('u w');p1,p2=s.symbols('pk1 pk2')
assert s.diff(onshell.subs(pdv,u*p1+w*p2),u,w)==-2*p1*p2/T
# expansion of NG determinant for two different scalar species; exact quartic coefficients.
x,y,r=s.symbols('x y r');det=(1+x/T)*(1+y/T)-(r/T)**2
L=-T*(s.sqrt(det.subs({x:e*x,y:e*y,r:e*r})).series(e,0,3).removeO())
coef=s.expand(L).coeff(e,2)
assert s.simplify(coef-(x*x+y*y-2*x*y+4*r*r)/(8*T))==0
# Two soft legs (p1,p2) and hard legs P3,P4, 6D on shell; all in, P4=−P3−p1−p2.
# Mixed-species quartic vertex (up to Wick/Fourier factors) is
# 1/T[(k1.P3)(k2.P4)+(k1.P4)(k2.P3)−(k1.k2)(P3.P4)]
A,B,C=s.symbols('A B C');eps=s.symbols('eps')
# k1.P3 = eps A, k2.P3 = eps B, k1.k2=eps²C, P3.P4=eps²C.
M= ((eps*A)*(-eps*B-eps**2*C)+(-eps*A-eps**2*C)*(eps*B)-(eps**2*C)**2)/T
assert s.series(M,eps,0,3).removeO()==-2*eps**2*A*B/T
print('metric variation/LSZ cancellation and independent NG double-soft leading term agree')
