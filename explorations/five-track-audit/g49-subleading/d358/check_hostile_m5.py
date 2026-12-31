import sympy as s
from itertools import product
I=s.I
M=s.diag(-1,1,1,1)
def br(a,b): return s.det(s.Matrix.hstack(a,b))
def vec(P):
    return s.Matrix([(P[0,0]+P[1,1])/2,(P[0,1]+P[1,0])/2, (P[1,0]-P[0,1])/(2*I),(P[0,0]-P[1,1])/2])
def dot(a,b): return (a.T*M*b)[0]
# integer spinors, 4 conserved mom.
la=list(map(s.Matrix, [[1,0],[0,1],[1,2],[2,-1]]))
tb=[None,None,s.Matrix([2,3]),s.Matrix([1,4])]
tb[0]=-tb[2]-2*tb[3];tb[1]=-2*tb[2]+tb[3]
p=[vec(a*b.T) for a,b in zip(la,tb)]
assert sum(p,s.zeros(4,1))==s.zeros(4,1)
q=s.Matrix([3,5]);r=s.Matrix([7,11])
pol=[]
for i in range(4):
    e=vec(s.sqrt(2)*q*tb[i].T/br(q,la[i])) if i<2 else vec(s.sqrt(2)*la[i]*r.T/br(tb[i],r))
    assert s.simplify(dot(e,p[i]))==0 and s.simplify(dot(e,e))==0
    pol.append(e)
F=[(pi*ei.T-ei*pi.T)*M for pi,ei in zip(p,pol)]
tr=lambda *A:s.trace(s.prod(A))
t8=8*(tr(F[0],F[1],F[2],F[3])+tr(F[0],F[2],F[1],F[3])+tr(F[0],F[2],F[3],F[1]))-2*(tr(F[0],F[1])*tr(F[2],F[3])+tr(F[0],F[2])*tr(F[1],F[3])+tr(F[0],F[3])*tr(F[1],F[2]))
S=br(tb[0],tb[1])**2*br(la[2],la[3])**2
K=s.simplify(t8/16)
assert S==4*K
print('Explicit spinor-helicity check: S/K =',s.simplify(S/K))
# 6d local neutral contraction: choose generic torus zweibein, atomic
# selfdual H -> orthonormal H=f A^{-1/2} v_a ; v+ = (1,i), v-=(1,-i)
x,y,A=s.symbols('x y A',real=True,positive=True)
E=s.sqrt(A/y)*s.Matrix([[y,x],[0,1]])
G=E*E.T
vplus=s.Matrix([1,I]);vminus=s.Matrix([1,-I])
for va,vb,expected in [(vplus,vplus,0),(vminus,vminus,0),(vplus,vminus,2/A)]:
    a,b=E*va/s.sqrt(A),E*vb/s.sqrt(A)
    assert s.simplify((a.T*G.inv()*b)[0]-expected)==0
    # volume preserving wedge
    assert s.simplify(s.det(s.Matrix.hstack(a,b))/A-(s.det(s.Matrix.hstack(va,vb))/A))==0
print('Torus-local contractions depend on area, not shear or aspect ratio.')
# Constants of leading F4 -> compact loop; same normalisation as SWY section 5.
pi=s.pi
Mpl=s.symbols('Mpl',positive=True)
lam=4*pi**3/Mpl**4
for k in range(1,9):
    sig=sum(s.Rational(1,d) for d in s.divisors(k))
    # complex charge coefficient of the scalar determinant -log mass
    B=sig/(8*pi**2)
    assert s.simplify(s.Rational(1,2)*lam**2*4*B)==4*pi**4*sig/Mpl**8
print('Identical-particle 1/2 and full lattice sum give SWY leading normalisation.')
# Relational power counting: T5 and T3 = A T5, Mpl^-4 factor, local couplings
ell,alpha=s.symbols('ell alpha',positive=True)
relation=4*pi**2*ell**6/alpha**2
T5=1/((2*pi)**5*ell**6)
T3=s.simplify((A*T5).subs(ell**6,A*alpha**2/(4*pi**2)))
assert s.simplify(T3-1/((2*pi)**3*alpha**2))==0
L=s.symbols('L',integer=True,positive=True)
# each internal derivative and propagator cancel -> external E+4L total;
# D4F4 part extracted at order 8 permits rest from KK momenta.
assert s.simplify((T3**(-(L+1))*A**(-2*(L-1)))/(T3**-2) - (1/(T3*A*A))**(L-1))==0
print('Relative power-counting scale per extra loop: 1/(T3 A²) =', 1/(T3*A*A))
# State-sum determinant: for each R index I two leg spinors form 4x4 Lambda;
# integration of two Grassmann deltas gives det(Lambda)*delta4(total).
# Pf(P)=det(Lambda) for P=Lambda diag(J,J) Lambda^T.
def pf(P): return s.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])
J=s.Matrix([[0,1],[-1,0]])
for L0 in [s.Matrix([[1,2,3,4],[0,1,1,2],[2,3,1,0],[1,-2,3,4]]), s.Matrix([[4,1,3,2],[0,-2,1,4],[2,1,5,2],[3,2,1,-1]])]:
    P=L0*s.diag(J,J)*L0.T
    assert pf(P)==L0.det()
# 4d block P embeds exactly into null 6d and pf(P)=p^2 mostly plus.
a,b,c,d=s.symbols('a b c d')
B4=s.Matrix([[a+d,b-I*c],[b+I*c,a-d]])
P=s.BlockMatrix([[s.zeros(2),B4],[-B4.T,s.zeros(2)]]).as_explicit()
assert s.simplify(pf(P)+a*a-b*b-c*c-d*d)==0
print('Internal supersum two R indices gives det(Lambda)^2=s_channel^2.')
# Real quartic graph, 24^2 denominator of two vertices, perturbative 1/2!,
# 2 assignments of vertices, 12^2 labeled external leg attachments, 2! internal pairings.
assert s.Rational(1,2)*2*12**2*2/24**2 == s.Rational(1,2)
# Direct Fourier projection by Jacobi product along m, finitely many n suffice
# to resolve low fixed k. Use moderately small y for numerical stability.
import mpmath as mp
mp.mp.dps=60
Y=mp.mpf('0.7')
N=16
def reduced_logdet(x):
    return sum(2*mp.log((1-2*mp.exp(-2*mp.pi*n*Y)*mp.cos(2*mp.pi*n*x)+mp.exp(-4*mp.pi*n*Y))) for n in range(1,N+1))
for k in (1,2,3,4,5,6):
    got=mp.quad(lambda x:reduced_logdet(x)*mp.cos(2*mp.pi*k*x),[0,1])
    target=-2*sum(mp.mpf(1)/int(d) for d in s.divisors(k))*mp.exp(-2*mp.pi*k*Y)
    assert abs(got-target)<mp.mpf('1e-50')
    print('Fourier ratio k=',k,' value=',mp.nstr(got/(-2*mp.exp(-2*mp.pi*k*Y)),15))
