"""D97. Exact moments, stripped of the two common column factors."""
import sympy as S
a,t,x,b,c,e=S.symbols('a t x b c e')
R=S.Rational
z=(1-t)**2-(x-a)**2
def I(p,var,l,r):return S.integrate(S.expand(p),(var,l,r))
def T(p):return I(p,t,0,(1-a)/2)
V=2*b*a**2+R(2,5)*(b+c)
m=-c+a*(e-c)
F=(1-a)**3*(5+3*a)/16
P=I(3*b*x**2*z.subs(t,0)/2+3*c*z.subs(t,0)**2/8,x,a-1,0)-e*(1+a)**2*(1-a)**3/16
W=3*T(t**4*I(z,x,a-1+t,-t))
H=3*T(I(z*(2*b*x*x*t**3+R(2,5)*(b+c)*t**5)+z*z*c*t**3/2,x,a-1+t,-t)-e*t**4*z.subs(x,-t)**2/8)
print("Chain mass",S.factor(W), "and variation",S.factor(H))
rows=[]
for i in [1,2,3,0]:
 n=i or 2
 w=F**n if i else W
 h=n*P*F**(n-1) if i else H
 fact=S.factorial(n) if i else 1
 j=I((m-(n+R(3,4))*V)*w+h,a,-1,1)*S.rf(R(3,4),n)/fact
 row=[I(w,a,-1,1)*S.rf(R(1,2),n)/fact]+[j.coeff(q) for q in [b,c,e]]
 print(row, j.subs({b:-13,c:8,e:6}))
 rows.append(row)
M=S.Matrix(rows)

G=(a*a-1)*(13*a-2)/2
lost={b:-13,c:8,e:6}
D=S.factor((H-2*V*W-G*S.diff(W,a)).subs(lost))
assert S.expand(P-V*F-G*S.diff(F,a)).subs(lost)==0
assert S.expand(m-3*V/4-S.diff(G,a)).subs(lost)==0
assert S.factor(I(D,a,-1,a)-(a-1)**8*(a+1)*(4*a+5)/10080)==0
assert M[:3,:3].det()==R(307,11440000)
assert M.rank()==3 and M*S.Matrix([0,-13,8,6])==S.zeros(4,1)
j=I((m-R(15,4)*V)*W*F+H*F+W*P,a,-1,1)*S.rf(R(3,4),3)
r3=[I(W*F,a,-1,1)*S.rf(R(1,2),3)]+[j.coeff(q) for q in (b,c,e)]
print('Three successors, pair weight',r3,'response',j.subs(lost))
assert j.subs(lost)==R(19,2730)
M[3,:]=S.Matrix([r3])
assert M.det()==R(5833,187387200000)
print("One scale",S.Matrix([[0,0,2,-1]])*M.inv())
print("Two scales",S.Matrix([[0,2,-1]])*M.extract([0,1,3],[1,2,3]).inv())
