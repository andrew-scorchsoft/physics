"""D513 actual dipole boundary condition and finite-k source tests.
No inference of complete physical H7 or half-order.
"""
import sympy as S
# Antisymmetric dipole/field strengths, arbitrary coefficients.
n=4
M,F=S.zeros(n),S.zeros(n)
for i in range(n):
    for j in range(i+1,n):
        M[i,j]=S.Symbol(f'm{i}{j}');M[j,i]=-M[i,j]
        F[i,j]=S.Symbol(f'f{i}{j}');F[j,i]=-F[i,j]
contraction=sum(M[i,j]*F[i,j] for i in range(n) for j in range(n))
g,R=S.symbols('g R',positive=True)
area=2*S.pi**2*R**3;vol=S.pi**2*R**4/2
# <n_i n_j>=δij/4 in surface integral; Aν=g²Mνσ nσ/(2π²R³).
cross=S.factor(sum(F[i,j]*M[j,i] for i in range(n) for j in range(n))/n)
assert S.expand(cross+contraction/4)==0
source=contraction/2
assert S.expand(source+cross-source/2)==0
x=S.Matrix(S.symbols('x0:4',real=True));rr=(x.T*x)[0]
tail=g**2*(M*x)/(2*S.pi**2*rr**2)
corr=-g**2*(M*x)/(2*S.pi**2*R**4)
def div(V): return S.expand(sum(S.diff(V[i],x[i]) for i in range(n)))
def lap(V): return S.simplify(S.Matrix([sum(S.diff(v,y,2) for y in x) for v in V]))
assert div(tail)==0 and div(corr)==0
assert lap(tail)==S.zeros(n,1) and lap(corr)==S.zeros(n,1)
Fcor=S.Matrix(n,n,lambda i,j:S.diff(corr[j],x[i])-S.diff(corr[i],x[j]))
cc=S.factor(vol*sum(F[i,j]*Fcor[i,j] for i in range(n) for j in range(n))/(2*g**2))
assert S.expand(cc+cross)==0
l,r=S.symbols('l r',positive=True)
mass=S.integrate(2*S.pi**2*r**3/(4*S.pi*l)**2*S.exp(-r**2/(4*l)),(r,0,R))
assert S.simplify(mass-(1-(1+R**2/(4*l))*S.exp(-R**2/(4*l))))==0
# D508 pure NS canonical level-h packet; literal c∂c bpz signs.
k=S.Matrix(S.symbols('k1:5',real=True));h=2*(k.T*k)[0]
Q=S.zeros(12);b0=S.zeros(12);Y,B,C,D=0,1,6,11
Q[B,Y]=-h;Q[C,B]=-S.Rational(1,2);Q[D,C]=-h
for i,j,ki in zip(range(2,6),range(7,11),k):
    Q[i,Y]=ki;Q[j,i]=-h;Q[C,i]=-ki;Q[j,B]=-ki;Q[D,j]=ki;b0[i,j]=-1
b0[Y,B]=-1;b0[C,D]=-1
assert S.simplify(Q*Q)==S.zeros(12)
assert S.simplify(Q*b0+b0*Q-h*S.eye(12))==S.zeros(12)
null={k[0]:1,k[1]:S.I,k[2]:0,k[3]:0}
assert h.subs(null)==0 and Q[:,Y].subs(null)!=S.zeros(12,1)
# Rank-one cone gamma=s⊗t, antisymmetric SU4 contraction zero;
# finite-momentum photon compensator generally nonzero in dotted spinor space.
sigma=S.Matrix([[0,1],[-1,0]])
s0=S.Matrix([1,2]);lam=S.Matrix([3,4]);t=S.Matrix([2,3,5,7])
A=S.zeros(4);A[0,1]=1;A[1,0]=-1;A[2,3]=2;A[3,2]=-2
assert (t.T*A*t)[0]==0
comp=lam*(lam.T*sigma*s0)[0]
assert comp!=S.zeros(2,1)
# Null k times nonzero compensator produces independent (1,1) tensor.
assert S.Matrix([1,S.I,0,0])*comp.T!=S.zeros(4,2)
# Generic 4pt complex spinor data, rank2 q and rank2 Qbar; P=0.
L=S.Matrix([[1,0,1,2],[0,1,3,4]])
T=S.Matrix([[-1,-3,1,0],[-2,-4,0,1]])
assert L*T.T==S.zeros(2)
assert L.rank()==T.rank()==2
assert all(L[:,i]!=S.zeros(2,1) and T[:,i]!=S.zeros(2,1) for i in range(4))
# q spans the annihilated two forms; complement eta3/eta4 has two independent derivatives.
assert S.Matrix.vstack(L,S.Matrix([[0,0,1,0],[0,0,0,1]])).det()!=0
assert T[:,2:].det()!=0
print("PASS exact affine dipole half-source boundary term, fixed-potential compensation, Q_NS finite-k and rank-one source/quotient checks")

