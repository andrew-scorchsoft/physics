import sympy as s
a,u,w,K,P,T=s.symbols('a u w K P T')
D=(1-u)**2-(w-a)**2
def iq(f):
 f=s.integrate(s.expand(f),(w,a-1+u,-u))
 return iu(f)
def iu(f): return s.factor(s.integrate(s.expand(f),(u,0,(1-a)/2)))
def ia(f): return s.factor(s.integrate(s.expand(f),(a,-1,1)))
mu=-P+a*(T-P)
phi=2*K*a*a+s.Rational(2,5)*(K+P)
F=iq(3*u**4*D)
G=iq(3*u**3*((2*K*w*w+s.Rational(2,5)*(K+P)*u**2)*D+P*D**2/2))-3*T/8*iu(u**4*D.subs(w,-u)**2)
print('F',F,'G',s.collect(s.factor(G),[K,P,T]))
print('f',iq(3*D))
for e in K,P,T:
 print(e,s.factor(G.diff(e)))
A=s.Rational(3,4)*ia(F)
R=s.Rational(21,16)*ia((mu-s.Rational(11,4)*phi)*F+G)
print("A",A,"R",R,"lost",R.subs({K:-13,P:8,T:6}))
M=s.Matrix([['2/5','-21/50','-21/50','-7/20'],['3/14','-101/400','-81/400',0],['83/572','-59/320','-107/832',0],[A,*[R.diff(e) for e in (K,P,T)]]])
for i in (1,2):M[i,3]=(13*M[i,1]-8*M[i,2])/6
d=D.subs(u,0)
f=iq(3*D)
psi=s.factor(s.integrate(s.expand(3*K*w*w*d/2+3*P*d**2/8),(w,a-1,0))-(1+a)**2*(1-a)**3*T/16)
g=(a*a-1)*(13*a-2)/2
lost={K:-13,P:8,T:6}
B=s.factor((G-2*phi*F-g*F.diff(a)).subs(lost))
print('psi',psi,'check',s.factor((psi-phi*f-g*f.diff(a)).subs(lost)), 'B',B)
def test(f1,g1,n,fac=1):
 c=s.rf(s.Rational(3,4),n)/fac
 A=s.rf(s.Rational(1,2),n)*ia(f1)/fac
 R=c*ia((mu-(n+s.Rational(3,4))*phi)*f1+g1)
 M[3,:]=s.Matrix([[A,*[R.diff(e) for e in (K,P,T)]]])
 print(n,A,R,R.subs(lost),M.det())
 if M.det(): print(s.Matrix([[0,0,2,-1]])*M.inv())
 return M.copy()
M3=test(F*f,G*f+psi*F,3)
M3[2,:]=s.Matrix([[s.Rational(1,210),*[R.diff(e) for e in (K,P,T)]]])
print(M3, M3.det(),s.Matrix([[0,0,2,-1]])*M3.inv())
H=iq(D**3/8)
def top(f):return s.factor(s.integrate(s.expand(f),(w,a-1,0)))
J=top(3*s.Rational(1,8)*(K*w*w*d**3/6+P*d**4/48))-iu(3*T*s.Rational(1,8)*D.subs(w,-u)**4/48)
print('all chains final far',H,J)
test(H,J,2)
print('mixed chains')
X=test(H-F,J-G,2)
X[2,:]=M3[2,:]
print(X,X.det(),s.Matrix([[0,0,2,-1]])*X.inv())
assert X.det()==s.Rational(11,36000000)
print('Two-scale contrast',s.Matrix([[0,2,-1]])*X.extract([0,1,3],[1,2,3]).inv())
