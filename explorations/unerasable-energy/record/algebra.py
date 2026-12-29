"""Exact algebra for the record question (sympy). Signature (-+++), c=1.
A. Uniform-potential test: feed H_00 = chi(x) w(t) to the linearised Einstein operator; where grad chi = 0 the
   result must vanish (outside apparatus only). Repeat with a Fierz-Pauli mass and for a scalar.
B. Family K = a I1 + b I2, all two-derivative kinetic terms killed by h = k k. Exchange between conserved sources.
C. Four Maxwell fields coupled to T^{mu a}: on-shell residue = graviton + dilaton. PPN gamma of the mixture.
"""
import sympy as sp, itertools as it
t,x,y,z,m=sp.symbols('t x y z m',real=True); X=(t,x,y,z); eta=sp.diag(-1,1,1,1); R4=range(4)
chi=sp.Function('chi')(x,y,z); w=sp.Function('w')(t)
def G(h):                                   # linearised Einstein tensor, h_{mu nu} lower
    d=lambda f,*i: sp.diff(f,*[X[j] for j in i])
    up=lambda i:eta[i,i]
    tr=sum(up(a)*h[a,a] for a in R4)
    box=lambda f:sum(up(a)*d(f,a,a) for a in R4)
    Ric=sp.Matrix(4,4,lambda i,j: sp.Rational(1,2)*(sum(up(a)*(d(h[a,j],a,i)+d(h[a,i],a,j)) for a in R4)-box(h[i,j])-d(tr,i,j)))
    S=sum(up(a)*Ric[a,a] for a in R4)
    return (Ric-eta*S/2).applyfunc(sp.expand)
H=sp.zeros(4); H[0,0]=chi*w
g=G(H)
print("A. G_lin[chi w dt dt]: 00:",g[0,0]," 0i:",[g[0,i] for i in (1,2,3)])
print("   xx:",g[1,1],"  xy:",g[1,2])
flat=lambda e: sp.simplify(e.subs(chi,1).doit())
print("   inside R (chi=1): GR ->",g.applyfunc(flat)==sp.zeros(4))
tr=sum(eta[a,a]*H[a,a] for a in R4)
mass=(m**2/2*(H-eta*tr)).applyfunc(flat)
print("   Fierz-Pauli mass term inside R:",mass.tolist())
# pairing: int f^{mu nu} h_{mu nu} = int chi w G_00[h]: check for arbitrary h by integrating by parts = self-adjointness
hs=sp.Matrix(4,4,lambda i,j: sp.Function('h%d%d'%(min(i,j),max(i,j)))(*X)); g00=G(hs)[0,0]
print("   G_00[h] =",sp.simplify(g00-sp.Rational(1,2)*(sum(sp.diff(hs[i,j],X[i],X[j]) for i in (1,2,3) for j in (1,2,3))
   -sum(sp.diff(hs[j,j],X[i],2) for i in (1,2,3) for j in (1,2,3)))),"+ (d_i d_j h_ij - lap h_jj)/2, i.e. a spatial divergence")
# B
a,b,k2=sp.symbols('a b k2'); k=sp.Matrix(sp.symbols('k0:4',real=True)); ku=eta*k
ksq=(k.T*ku)[0]
hh=sp.Matrix(4,4,lambda i,j: sp.Symbol('H%d%d'%(min(i,j),max(i,j))))
def quad(h):
    hu=eta*h*eta; kh=h*ku; tr=(eta*h).trace(); hkk=(ku.T*h*ku)[0]
    kh2=(kh.T*eta*kh)[0]; hh2=sum(h[i,j]*hu[i,j] for i in R4 for j in R4)
    return ksq*hh2-kh2, ksq*tr**2-2*tr*hkk+kh2
I1,I2=quad(hh)
var=list(dict.fromkeys(hh)); sub={hh[i,j]:k[i]*k[j] for i in R4 for j in R4}
print("B. I1 and I2 both annihilate h=kk:",all(sp.expand(sp.diff(I,v).subs(sub))==0 for I in (I1,I2) for v in var))
e=sp.Matrix(sp.symbols('e0:4')); sub2={hh[i,j]:k[i]*e[j]+k[j]*e[i] for i in R4 for j in R4}
full=[sp.expand(sp.diff(a*I1+b*I2,v).subs(sub2)) for v in var]
print("   full gauge invariance needs:",sp.solve([sp.factor(f.subs({k[0]:2,k[1]:1,k[2]:0,k[3]:1,e[0]:0,e[1]:0,e[2]:1,e[3]:0})) for f in full if f!=0],[b]))
# exchange, k static along z: solve (dK/dh) = -T for conserved T (T_{3 mu}=0), k=(0,0,0,q)
q=sp.symbols('q',positive=True); st={k[0]:0,k[1]:0,k[2]:0,k[3]:q}
def T(n):
    M=sp.zeros(4)
    for i,j in it.combinations_with_replacement((0,1,2),2): M[i,j]=M[j,i]=sp.Symbol('%s%d%d'%(n,i,j))
    return M
T1,T2=T('T'),T('S')
L=sp.expand((a*I1+b*I2).subs(st))/2-sum(hh[i,j]*eta[i,i]*eta[j,j]*T1[i,j] for i in R4 for j in R4)
sol=sp.solve([sp.diff(L,v) for v in var],var,dict=True)[0]
A=sp.expand(sum(hh[i,j].subs(sol)*eta[i,i]*eta[j,j]*T2[i,j] for i in R4 for j in R4)*q**2*a)
dot=sum(T1[i,j]*T2[i,j]*eta[i,i]*eta[j,j] for i in R4 for j in R4); t1=(eta*T1).trace(); t2=(eta*T2).trace()
beta=sp.Rational(1,6)+1/(3*(1+3*b/a))
print("   exchange - [T.S - TS/2 + beta TS] =",sp.simplify(A-(dot-t1*t2/2+beta*t1*t2)),"  beta =",sp.simplify(beta))
print("   beta at b=-a (GR):",sp.simplify(beta.subs(b,-a)),"  b=0 (four Maxwell fields):",beta.subs(b,0))
# C gamma
B=sp.symbols('beta',nonnegative=True)
nr=sp.Rational(1,2)+B; light=1
print("C. gamma(beta) =",sp.factor(light/nr-1)," beta=1/2 ->",(light/nr-1).subs(B,sp.Rational(1,2)))
print("   Cassini |gamma-1| ~ 2.3e-5 -> beta <~",float(2.3e-5/4))
