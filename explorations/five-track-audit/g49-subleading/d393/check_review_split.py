"""Independent exact split-heat / finite boundary source / D390 collar checks."""
import sympy as s

b1,b2,x1,x2=s.symbols("b1 b2 x1 x2", real=True)
bs=[b1,b2]; xs=[x1,x2]
def same(a,b=0): assert s.expand(a-b).simplify()==0, (a,b)
def heatgen(C,f):
    return s.expand(sum(C[i,j]*s.diff(f,xs[i],xs[j])/2 for i in range(2) for j in range(2)))
def heat(C,f):
    ans=f
    for n in range(1,4):
        f=heatgen(C,f)/n
        ans+=f
    return s.expand(ans)
def split(i,f): return s.diff(f,bs[i])-s.diff(f,xs[i])
CH=s.Matrix([[1+b1+b2**2,b1*b2],[b1*b2,2+b2+b1**2]])
CT=s.Matrix([[10,1],[1,10]])
CL=CT-CH
u,v=x1+b1,x2+b2
W=u**3*v**2+u*v+u**4+3
H=heat(CH,W)
for i in range(2):
    same(split(i,H),heatgen(CH.diff(bs[i]),H))
    for j in range(2):
        same(split(i,split(j,H)),heatgen(CH.diff(bs[i],bs[j]),H)+heatgen(CH.diff(bs[i]),heatgen(CH.diff(bs[j]),H)))
        same(s.diff(H,bs[i],bs[j])-s.diff(H,xs[i],xs[j]),
             split(i,split(j,H))+s.diff(split(i,H),xs[j])+s.diff(split(j,H),xs[i]))
F=heat(CL,H)
same(F,heat(CT,W))
for i in range(2):
    same(split(i,F))
    for j in range(2): same(split(i,split(j,F)))
print("Matrix covariance, mixed two marks, complete semigroup: exact pass")

# Hard/neutral ratio; direct independent polynomial application
H0=heat(CH,1+u**2); H1=heat(CH,u*v+v**2+3)
# Work with the common denominator H0**3, forming quotient-rule
# numerators directly rather than expensive repeated rational expansions.
for i in range(2):
    CP=CH.diff(bs[i])
    lhs=(split(i,H1)*H0-H1*split(i,H0))*H0
    rhs=0
    for l,m in [(l,m) for l in range(2) for m in range(2)]:
        d0l,d0m=s.diff(H0,xs[l]),s.diff(H0,xs[m])
        d1l,d1m=s.diff(H1,xs[l]),s.diff(H1,xs[m])
        # H0³ R_lm from the ordinary quotient rule.
        rlm=H0**2*s.diff(H1,xs[l],xs[m])-H0*(d1l*d0m+d1m*d0l+H1*s.diff(H0,xs[l],xs[m]))+2*H1*d0l*d0m
        drift=2*d0l*(d1m*H0-H1*d0m)
        rhs+=CP[l,m]*(rlm+drift)/2
    same(lhs,rhs)
print("Normalized ratio reference drift: exact pass")

# Scalar source fixture with independent chain differentiation
y,phi,beta,C,alpha,lam=s.symbols("y phi beta C alpha lam",positive=True)
Y=y+phi
Cb=C+beta/s.sqrt(y)-beta/s.sqrt(Y)
A=s.exp(-2*s.pi*Y)*(1+lam*Cb/(1+alpha*Cb))
bg=lambda f:s.diff(f,y); mark=lambda f:s.diff(f,phi)
S=lambda f:bg(f)-mark(f)
SA=S(A)
D=(bg(bg(A))-mark(mark(A))).subs(phi,0)
same(D,(S(S(A))+2*mark(S(A))).subs(phi,0))
assert s.simplify(mark(S(A)).subs(phi,0))!=0
# In affine physical coordinate Y, the derivative holding high fixed is d_phi.
# E=physical - derivative, multiplied by y².
E=-y*y*D
target=s.exp(-2*s.pi*y)*(-2*s.pi*beta*lam*s.sqrt(y)/(1+alpha*C)**2-3*beta*lam/(4*s.sqrt(y)*(1+alpha*C)**2)-alpha*beta**2*lam/(2*y*(1+alpha*C)**3))
same(E,target)
print("Frozen-high defect: mixed cross term indispensable, exact pass")

# Finite Dirichlet boundary/source lemma, two interior variables.
b,j1,j2,a,kappa=s.symbols("b j1 j2 a kappa", real=True)
K=s.Matrix([[2,-1],[-1,2]]); vv=K*s.ones(2,1); Sigma=(K+a*s.eye(2)).inv(); mu=Sigma*(s.Matrix([j1,j2])+b*vv)
RR=1+kappa*(Sigma[0,0]+mu[0]**2+Sigma[0,1]+mu[0]*mu[1])
L=lambda f:vv[0]*s.diff(f,j1)+vv[1]*s.diff(f,j2)
same(s.diff(RR,b),L(RR))
same(s.diff(RR,b,2),L(L(RR)))
# explicit boundary-dependent sector weight; normalized source identity fails
RRbad=(1+kappa*b)*RR
B=s.diff(RRbad,b)-L(RRbad)
same(B,kappa*RR)
same(s.diff(RRbad,b,2)-L(L(RRbad)),s.diff(B,b)+L(B))
print("Dirichlet finite source and explicit boundary-defect fixture: exact pass")

# D390 collar radial IBP after h integration; no information about independent k.
n=s.symbols("n",nonnegative=True,integer=True)
same((14+4*n)-2*3-4*(n+2))
for N in range(0,5):
    a0=s.Rational(3,8)
    def integral(j): return s.gamma(s.Rational(j+1,2))*a0**(-s.Rational(j+1,2))/2
    base=2*N+2
    m=integral(base+1)/integral(base)
    same(a0*integral(base+3)/integral(base),(N+2)*m)
    same((14+4*N)*m-2*3*m-4*a0*integral(base+3)/integral(base))
m2=s.gamma(4)/s.gamma(s.Rational(7,2))
same(4*s.pi**s.Rational(3,2)*m2,64*s.pi/5)
k,c,e0,e1,e2=s.symbols("k c e0 e1 e2")
sol=s.solve([k+2*c+e0,k+c+e1],[k,c])
same((k+e2).subs(sol),e0-2*e1+e2)
print("All-n radial collar cancellation and residual protected-row system: exact pass")
