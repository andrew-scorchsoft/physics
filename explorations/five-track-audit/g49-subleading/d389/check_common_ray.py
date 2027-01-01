"""Independent root reproduction: bridge, whole-pole stub, Ward, hard recoil."""
import sympy as s
from itertools import permutations
A,B,L,alpha,lam,a,b=s.symbols('A B L alpha lambda a b',positive=True)
I=s.I; G=s.eye(10); n,d,m=G[:,0],G[:,4],G[:,1]
p=A*(n+I*d); k=B*(n-I*d); P=p+k; P2=s.expand(P.dot(P)); assert P2==4*A*B
QN=(A+B)**2; assert s.factor(QN/P2-s.Rational(1,2)-(A/B+B/A)/4)==0
short=QN*(1-s.exp(-alpha*L*P2/2))/P2
assert s.simplify(s.limit(short,A,0,dir='+')-alpha*L*B**2/2)==0
assert s.limit(s.limit(short,A,0,dir='+'),B,0,dir='+')==0
M=G-n*P.T/P.dot(n); H=M*s.diag(*range(1,11))*M.T
assert s.simplify(P.T*H)==s.zeros(1,10)
stress=p*k.T+k*p.T; contr=lambda X,Y:s.trace(X.T*Y)
assert s.factor(contr(stress,H)/P2+A/(2*B)*contr((p/A)*(p/A).T,H))==0
assert s.limit(s.factor(contr(stress,H)/P2),A,0,dir='+')==0
Hb=d*d.T; assert s.factor(contr(stress,Hb)/P2)==s.Rational(1,2)
ell=k/(2*A*B); ell0=(n+I*m)/A; v=ell0-ell; h=p*v.T+v*p.T
assert s.simplify(p.dot(v))==0 and s.simplify(v.dot(k))==B/A
assert s.simplify(k.dot(h*k)-P2*v.dot(k))==0
D_p,D_v=s.symbols('Dp Dv',nonzero=True)
assert s.simplify(2*I*D_v*(s.exp(I*D_p)-1)+2*D_p*D_v*(s.exp(I*D_p)-1)/(I*D_p))==0
w=-1-(A+B)/2
Ks=[s.Matrix([1,I,0,0]),s.Matrix([1,-I,0,0]),w*s.Matrix([1,0,I,0]),w*s.Matrix([1,0,-I,0])]
assert all(s.simplify(K.dot(K))==0 for K in Ks)
assert s.simplify(sum(Ks,s.zeros(4,1))+(A+B)*s.eye(4)[:,0])==s.zeros(4,1)
elln=s.eye(4)[:,0]/(2*A)
assert s.simplify(sum(K.dot(elln) for K in Ks)+B/(2*A)+s.Rational(1,2))==0
# Finite trace contact is transported on a field redefinition, not dropped.
C,Cp,K,T,J,g,W=s.symbols('C Cp K T J g W'); c=s.Rational(2,5)
S=K*C**2/2+(J+g*W*(c*K+T))*C
assert s.expand(S.subs(C,Cp-g*c*W)-(K*Cp**2/2+(J+g*W*T)*Cp-g*c*J*W-g**2*c*T*W**2-g**2*c**2*K*W**2/2))==0
assert s.simplify(s.diff(S.subs(C,-(J+g*W*(c*K+T))/K),J,g).subs(g,0)+W*c+W*T/K)==0
# Real-normal analytic continuation to tangent-null momenta.
ep=(n+I*m)/s.sqrt(2); em=(n-I*m)/s.sqrt(2)
p=a*(ep-lam**2*em/2)-a*lam*d; k=-b*(em-lam**2*ep/2)+b*lam*d
assert s.simplify(p.dot(p))==s.simplify(k.dot(k))==0
assert s.simplify(p.dot(k)+a*b*(1+lam**2/2)**2)==0
assert s.simplify(p[:4,0].dot(p[:4,0])+a*a*lam**2)==0
assert s.simplify(k[:4,0].dot(k[:4,0])+b*b*lam**2)==0
ell=k/p.dot(k)
assert s.simplify(ell.dot(k))==0 and s.simplify(ell.dot(p))==1
assert s.simplify(ell[4]+lam/(a*(1+lam**2/2)**2))==0
assert s.simplify(p.subs(lam,s.sqrt(2))-I*a*s.sqrt(2)*(m+I*d))==s.zeros(10,1)
assert s.simplify(k.subs(lam,s.sqrt(2))-I*b*s.sqrt(2)*(m-I*d))==s.zeros(10,1)
# Finite moments of regular weight-six marked polynomial tail.
for i in range(4):
 for j in range(4-i):
  for order in range(7): assert 13+2*(j-i)-order>-1
print('Common-ray, Ward, finite contact, controlled bridge and tail moments: PASS')
