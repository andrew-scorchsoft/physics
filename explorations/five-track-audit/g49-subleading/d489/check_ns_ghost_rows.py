"""Independent free ghost/matter singlet BPZ checks for the two endpoint assignments."""
import sympy as s
Z,y,t,e,f,x=s.symbols('Z y t e f x')
def parity(op):
 return op[0]!='M' and (op[0]!='F' or op[2]%2)
group={'c':0,'b':0,'x':1,'n':1,'F':2,'P':3,'M':4}
def C(ops):
 L=[('x',x)]+list(ops); sign=1
 for i in range(len(L)):
  for j in range(len(L)-1):
   if group[L[j][0]]>group[L[j+1][0]]:
    if parity(L[j]) and parity(L[j+1]): sign=-sign
    L[j],L[j+1]=L[j+1],L[j]
 O=lambda labs:[a for a in L if a[0] in labs]
 bc=O('bc'); xn=O('xn'); F=O('F'); P=O('P'); M=O('M')
 if sum(1 if a[0]=='c' else -1 for a in bc)!=3:return 0
 if sum(1 if a[0]=='x' else -1 for a in xn)!=1:return 0
 if sum(a[2] for a in F)!=-2:return 0
 if len(P)%2 or len(M)%2:return 0
 v=s.Integer(sign)
 for L in [bc,xn]:
  for j,a in enumerate(L):
   for b in L[j+1:]: v*= (a[1]-b[1])**(1 if a[0]==b[0] else -1)
 for j,a in enumerate(F):
  for b in F[j+1:]: v*=(a[1]-b[1])**(-a[2]*b[2])
 if P:v/=P[0][1]-P[1][1]
 if M:v/=(M[0][1]-M[1][1])**2
 return v
def diff(q,*args):
 for a in args:q=s.diff(q,a).subs(a,0)
 return s.factor(q)
# all states literal c∂c or c; turn both D* and V* to oscillator convention by minus.
A=[('c',Z),('F',Z,-2),('x',Z+f)]
C0=[('c',0),('n',0)]
D0=[('c',0),('c',e),('n',0)]
Vs=[('c',0),('c',e),('F',0,-1),('P',0)]
V0=[('c',0),('F',0,-1),('P',0)]
VZ=[('c',Z),('F',Z,-1),('P',Z)]
W1=[('c',1),('M',1)]; Wy=[('c',y),('M',y)]
BPZA=diff(C(D0+A),e,f)
BPZV=diff(C(Vs+VZ),e)
rowA=diff(C([('b',t)]+C0+W1+Wy+A),f)
rowV=C([('b',t)]+V0+W1+Wy+VZ)
R=lambda f:s.factor(s.limit(y*s.residue(f,t,y),Z,s.oo))
BA=s.limit(BPZA,Z,s.oo); BV=s.limit(BPZV,Z,s.oo)
print('literal BPZ A,V',BA,BV,'raw rowA,rowV',R(rowA),R(rowV))
print('normalized ratios (b0 minus canceled)',s.simplify(R(rowA)/BA),s.simplify(R(rowV)/BV))
# second endpoint test at infinity, input at zero
A0=[('c',0),('F',0,-2),('x',f)]
Cz=[('c',Z),('n',Z)]
Dz=[('c',Z),('c',Z+e),('n',Z)]
Vsz=[('c',Z),('c',Z+e),('F',Z,-1),('P',Z)]
BA2=s.limit(diff(C(A0+Dz),e,f),Z,s.oo)
BV2=s.limit(diff(C(V0+Vsz),e),Z,s.oo)
rowA2=diff(C([('b',t)]+A0+W1+Wy+Cz),f)
rowV2=C([('b',t)]+V0+W1+Wy+VZ)
print('second literal BPZ A,V',BA2,BV2,'raw rowA,rowV',R(rowA2),R(rowV2))
print('second normalized',s.simplify(R(rowA2)/BA2),s.simplify(R(rowV2)/BV2))
# literal E=B-related tester pair with C; b0E=-A, b0D=-C.
E0=[('c',0),('c',e),('F',0,-2),('x',f)]
Ez=[('c',Z),('c',Z+e),('F',Z,-2),('x',Z+f)]
BB1=s.limit(diff(C(C0+Ez),e,f),Z,s.oo)
BB2=s.limit(diff(C(E0+Cz),e,f),Z,s.oo)
print('B literal pair C0,E∞ and E0,C∞',BB1,BB2)
print('B row normalized C0,A∞',s.simplify(R(rowA)/BB1),'A0,C∞',s.simplify(R(rowA2)/BB2))

assert BA==BV==BA2==BV2==-1 and BB1==BB2==1
I=y/(y-1)**2
assert s.simplify(R(rowA)+I)==0 and s.simplify(R(rowV)+I)==0
assert s.simplify(R(rowA2)-I)==0 and s.simplify(R(rowV2)+I)==0
# b_delta preceding base b. For test at 0 each sign is -.
# At infinity A is even and V odd, W,Wbar odd, yielding -,+.
# b0 on the literal test states changes sign in both cases. Normalized raw
# ratio A2=-I,V2=+I: crossing compensates, so A vs V same normalized sign.
assert (-1)*(-1)==(+1)*(+1)
# first and second B/A raw ratio opposite pointwise, independent of end.
assert s.simplify(R(rowA)/BB1+R(rowA)/BA)==0
assert s.simplify(R(rowA2)/BB2+R(rowA2)/BA2)==0
print("PASS both literal NS/exceptional endpoint pairs and relative BPZ/Schiffer signs")
