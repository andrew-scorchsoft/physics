"""D346 second-wave: local DD auxiliary BRST/PCO contour & paired descent.
Uses SWY A.25/28, B.2/3 disk conventions; no complete physical cycle."""
import sympy as s
a,b,d,e,u,y,z,t,x=s.symbols('a b d e u y z t x', nonzero=True)
# Q(c dc e^-2phi dxi): only leading b eta deta term contributes;
# ghost contraction -c/u^2; deta dxi -2/u^3; exp OPE u^4.
q_res=s.expand(-s.Rational(1,4)*(-1/u**2)*(-2/u**3)*u**4).coeff(u,-1)
assert q_res==-s.Rational(1,2)
G=(z+t-2*x)/4-(x-z)*(x-t)/(2*(y-x))
# BRST Ward: xi(y) Q(auxiliary) using ghost vandermonde, phi OPE, xi eta.
V=(z-t)*(z-x)*(t-x)
W=q_res*V/(z-t)/(y-x)
assert s.cancel(G-W-(z+t-2*x)/4)==0
# contour constant for arbitrary real analytic germ (remaining jets arbitrary)
f=x+a*u+b*u**2+d*u**3+e*u**4
G_series=s.series(G.subs(y,f),u,0,1).removeO().expand()
assert s.cancel(G_series.coeff(u,0)-(z+t-2*x)/4-(x-z)*(x-t)*b/(2*a*a))==0
Glin=G.subs(y,x+a*u)
assert s.cancel(s.series((G.subs(y,f)-Glin),u,0,1).removeO()-(x-z)*(x-t)*b/(2*a*a))==0
# Form the zero-level contractible pair a=xi, b=Qa and retained ghost1,ghost2 x,xd.
# On pair QH+HQ=1; on retained states it is zero.
Q=s.zeros(4); Q[1,0]=1
H=s.zeros(4); H[0,1]=1
P=s.diag(0,0,1,1)
assert Q**2==s.zeros(4) and Q*H+H*Q==s.eye(4)-P
C,J,eps=s.symbols('C J eps')
# BPZ pair <a,Qa>=-1/2; source J=-W^2/4 as in SWY B.2.
# scalar variation D_L(a)=eps*(vertical primitive on b)
R=s.Matrix([-2*J/C,0,0,0]); # equivalent H applied to properly raised source on b
source=Q*R
vert=s.Matrix([[0,eps,0,0]])
DL=vert*Q
sew=(DL*R)[0]; wall=-(vert*source)[0]
assert s.simplify(sew+wall)==0
# if physical ghost2 dual retained source is present, it must be excluded in this identity
sigma=s.symbols('sigma')
source2=source+s.Matrix([0,0,0,sigma])
vert2=s.Matrix([[0,eps,0,1]])
assert (vert2*P*source2)[0]==sigma
assert (vert2*Q*H*source2-vert2*source2)[0]==-sigma
print("Qaux =",q_res,"; jet constant =",s.simplify(G_series.coeff(u,0)))
print("paired sew and wall:",sew,wall,"; unmatched retained residual:",sigma)
# arbitrary real weighted PCO locations with sum weights 1. G is affine in 1/y.
p1,p2,w=s.symbols('p1 p2 w')
dG=s.cancel(w*G.subs(y,p1)+(1-w)*G.subs(y,p2)-G.subs(y,z))
dW=s.cancel(w*W.subs(y,p1)+(1-w)*W.subs(y,p2)-W.subs(y,z))
assert s.cancel(dG-dW)==0
print("arbitrary weighted PCO placements and general contour pass.")
