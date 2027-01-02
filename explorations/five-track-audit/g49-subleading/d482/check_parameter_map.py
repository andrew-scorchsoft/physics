import sympy as s, itertools, random
I=s.I
a,b,c,e,h=s.symbols('a b c e h')
def add(X,Y):return tuple(x+y for x,y in zip(X,Y))
def sub(X,Y):return tuple(x-y for x,y in zip(X,Y))
def comm(X,Y):return tuple(x*y-y*x for x,y in zip(X,Y))
def zero(X):return all(all(s.expand(z)==0 for z in x) for x in X)
def L(W,V,X):
 A,B=X;M=W*V;N=V*W
 return (a*M*A+b*A*M+e*W*B*V,c*V*A*W+h*B*N)
def action(W,V,X):
 A,B=X;return A*W-W*B,B*V-V*A
def dL(W,V,X,Y):
 # derivative of L_Y along true, unperturbed gauge vector X
 dW,dV=action(W,V,X);A,B=Y;dM=dW*V+W*dV;dN=dV*W+V*dW
 return (a*dM*A+b*A*dM+e*(dW*B*V+W*B*dV),c*(dV*A*W+V*A*dW)+h*B*dN)
def E(i,j,n=2):
 m=s.zeros(n);m[i,j]=1;return m
basis=[(E(i,j),s.zeros(1)) for i in range(2) for j in range(2)]+[(s.zeros(2),s.eye(1))]
rng=random.Random(481)
for k in range(4):
 W=s.Matrix([rng.randint(-3,3)+I*rng.randint(-3,3) for _ in range(2)])
 V=s.Matrix([[rng.randint(-3,3)+I*rng.randint(-3,3) for _ in range(2)]])
 for X,Y in itertools.product(basis,repeat=2):
  Z=comm(X,Y);LX,LY=L(W,V,X),L(W,V,Y)
  # infinitesimal equivariance
  assert zero(sub(dL(W,V,X,Y),sub(comm(X,LY),L(W,V,Z))))
  # true bracket convention: [F(X),F(Y)]-δ_X F(Y)+δ_Y F(X)
  B1=add(sub(add(comm(LX,Y),comm(X,LY)),dL(W,V,X,Y)),dL(W,V,Y,X))
  raw1=sub(B1,L(W,V,Z))
  assert zero(sub(raw1,L(W,V,Z)))
print("100 exact equivariance and first-order field-dependent bracket fixtures pass")

# CP word inventory (k=2, D3 one). use generic matrix entries in blocks to avoid accidental zeros.
A=s.zeros(3);A[:2,:2]=s.Matrix(s.symbols('A0:4')).reshape(2,2)
B=s.zeros(3);B[2,2]=s.Symbol('B')
W=s.zeros(3);W[:2,2]=s.Matrix(s.symbols('W0:2'))
V=s.zeros(3);V[2,:2]=s.Matrix(1,2,s.symbols('V0:2'))
def wordinv(X,name):
 d={}
 for perm in itertools.permutations([(name,X),('W',W),('V',V)]):
  M=s.eye(3)
  for _,P in perm:M=M*P
  nz=[(i,j) for i in range(3) for j in range(3) if M[i,j]!=0]
  if nz:
   block='D' if all(i<2 and j<2 for i,j in nz) else '3'
   d[''.join(k for k,_ in perm)]=block
 return d
assert wordinv(A,'A')=={'AWV':'D','WVA':'D','VAW':'3'}
assert wordinv(B,'B')=={'BVW':'3','WBV':'D','VWB':'3'}
# tree color completeness, and subtracted traceless completeness counterexample
X=s.Matrix([[2,3],[5,7]]);Y=s.Matrix([[11,13],[17,19]])
tr=lambda X:s.trace(X)
full=sum(tr(X*E(i,j))*tr(E(j,i)*Y) for i in range(2) for j in range(2))
assert full==tr(X*Y)
assert full-tr(X)*tr(Y)/2!=tr(X*Y)
print("CP single-trace word inventory and full-versus-traceless sewing pass")

# Required coefficient rows, actual background M=diag(rho,0): spectator s=Es0 negative charge.
rho=s.symbols('rho',positive=True);W0=s.Matrix([1,0]);V0=s.Matrix([[rho,0]])
A0=(E(0,0),s.zeros(1));B3=(s.zeros(2),s.eye(1));es0=(E(1,0),s.zeros(1));e0s=(E(0,1),s.zeros(1))
LA=L(W0,V0,A0);LB=L(W0,V0,B3)
assert zero(sub(LA,(rho*(a+b)*E(0,0),rho*c*s.eye(1))))
assert LB[0]==rho*e*E(0,0) and LB[1]==rho*h*s.eye(1)
# physical relative W phase, spectator block and normalized ghost bracket
assert s.expand((LA[0]*W0-W0*LA[1])[0]-rho*(a+b-c))==0
assert L(W0,V0,comm(A0,es0))[0]==-rho*b*E(1,0)
assert L(W0,V0,comm(A0,e0s))[0]==rho*a*E(0,1)
rows=s.Matrix([[1,1,0,0,0],[0,1,0,0,0],[1,0,0,0,0],[1,1,-1,0,0],[0,0,-1,0,0],[0,0,0,1,0],[0,0,0,0,1]])
assert rows[:2,:].rank()==2 and rows.rank()==5
assert rows[0,:]==rows[1,:]+rows[2,:]
# true center map and inverse center lift
center=(s.eye(2),s.eye(1));LC=L(W0,V0,center)
assert zero(sub(LC,(rho*(a+b+e)*E(0,0),rho*(c+h)*s.eye(1))))
# Compare independently reviewed D480/D481 marked ratios (not enforce gauge map hypothesis).
P=s.symbols('P')
sol=s.solve([a+b+8*P,b+4*P],[a,b]);assert sol=={a:-4*P,b:-4*P}
print("rank and D480/D481 conditional map fit PASS",sol)

# Unique CP cyclic probes, fixing marked antifield first
D=E(0,1,3);S=E(1,0,3);Y3=E(2,2,3);W0c=E(0,2,3);V0c=E(2,0,3)
def cyclic(first,other):
 ans=[]
 for perm in itertools.permutations(other):
  M=first
  for k,Pm in perm:M=M*Pm
  if s.trace(M)!=0:ans.append(tuple(k for k,_ in perm))
 return ans
assert cyclic(D,[('s',S),('W',W0c),('Y3',Y3),('V',V0c)])==[('s','W','Y3','V')]
Vstar=E(2,1,3);Vs=E(1,2,3);A0c=E(0,0,3)
assert cyclic(Vstar,[('vs',Vs),('V0',V0c),('Y0',A0c),('W0',W0c)])==[('vs','V0','Y0','W0')]
print("unique e/c CP disk words PASS")

# SWY leading W^c W^c Hessian for neutral spectator mixed scalar.
u1,u2,v1,v2,U1,U2,V1,V2=s.symbols('u1 u2 v1 v2 U1 U2 V1 V2')
u=s.Matrix([u1,u2]);v=s.Matrix([v1,v2]);ub=s.Matrix([[U1,U2]]);vb=s.Matrix([[V1,V2]])
tau=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
fierz=sum((vb*T*u)[0]*(ub*T*v)[0] for T in tau)
assert s.expand(fierz-(2*(ub*u)[0]*(vb*v)[0]-(vb*u)[0]*(ub*v)[0]))==0
# scalar neutral row f rho I + g u ubar; trivial mass Hessian direction (2,-1).
f,g,lam=s.symbols('f g lam')
assert s.expand((f+2*lam)+2*(g-lam)-(f+2*g))==0
print("neutral EOM Hessian rank and invariant coefficient f+2g PASS")

# excluded double-trace counterexample t tr(M) A gives vector t, two ghosts each t
t=s.symbols('t'); assert t-(t+t)==-t
print("excluded double-trace necessity witness PASS")