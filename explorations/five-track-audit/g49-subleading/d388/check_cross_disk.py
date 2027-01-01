"""D388 opposite cross rotation, mixed auxiliary and compact pure-A charts."""
import sympy as s
from itertools import product
import mpmath as m
m.mp.dps=40
a,b=s.symbols('a b',nonzero=True)
I=s.I
p=s.Matrix([a,I*a]); k=s.Matrix([b,-I*b])
C=s.Matrix.hstack(p,k)
T=s.simplify(C*s.Matrix([[0,1],[1,0]])*C.inv())
assert s.simplify(T.T*T-s.eye(2))==s.zeros(2)
assert s.simplify(T*p-k)==s.zeros(2,1)
assert s.simplify(T*k-p)==s.zeros(2,1)
T4=s.diag(1,1,-1,1); T4[:2,:2]=T
assert s.simplify(T4.det())==1
assert s.simplify(T4.T*T4-s.eye(4))==s.zeros(4)
T6=s.diag(1,1,-1,1,1,1);T6[:2,:2]=T
assert s.simplify(T6.det())==1
assert s.simplify(T6.T*T6-s.eye(6))==s.zeros(6)
# Mixed dotted bilinear involution w -> i sigma2 w*.
w1,w2=s.symbols('w1 w2',complex=True)
wc=s.Matrix([s.conjugate(w2),-s.conjugate(w1)])
w=s.Matrix([w1,w2])
sigmas=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
assert s.simplify((wc.conjugate().T*wc-w.conjugate().T*w)[0])==0
for sig in sigmas:
    assert s.simplify((wc.conjugate().T*sig*wc+w.conjugate().T*sig*w)[0])==0
# Four hard labels distinct or equal: all four-linear forms even.
u=s.Matrix(s.symbols('ux uy uz'))
J=[s.Matrix(s.symbols(f'j{i}x j{i}y j{i}z')) for i in range(5)]
odd=s.prod(v.dot(u) for v in J)
assert s.simplify(odd.subs({z:-z for z in u},simultaneous=True)+odd)==0
# If one hard component is replaced, four-linear moment need not vanish.
theta,phi=s.symbols('theta phi',real=True)
assert s.integrate(s.cos(theta)**4*s.sin(theta),(theta,0,s.pi))/2==s.Rational(1,5)

# A0 local ghost vertex on mixed cubic with W at 0,infinity.
x=s.symbols('x',nonzero=True)
Cgh=-x
G_A=s.simplify(-s.diff(Cgh,x)/4+Cgh/(2*x))
assert G_A==-s.Rational(1,4)
# Regular A;WW; one NS scalar two position moduli: zero one-mark angular FP.
th,delta=s.symbols('th delta',positive=True)
F=-5*s.cot(th)+3/s.sin(th)
assert s.simplify(s.diff(F,th)-(5-3*s.cos(th))/s.sin(th)**2)==0
assert s.limit(F+2/th,th,0)==0
assert s.limit(F.subs(th,s.pi-delta)-8/delta,delta,0)==0
# Exact finite-q angular beta recursion, independent quadrature on convergent D3 slice.
for Q in map(m.mpf, ['-3','-2','-1.5']):
    cut=m.mpf('1e-12')
    H=m.gamma((1-Q)/2)/(m.sqrt(m.pi)*m.gamma(1-Q/2))
    def kernel(t):
        return ((5-3*m.cos(t))*(1+Q*(1+m.cos(t))/2)/m.sin(t)**2*
                m.sin(t/2)**(-Q)-8/(m.pi-t)**2)
    FP=m.quad(kernel,[0,m.pi/2,m.pi-cut])-8/m.pi
    assert abs(FP-4*m.pi*Q*H)<m.mpf('1e-9')
# Ghost attached A pure two NS scalar compact chart.
A,z,v=s.symbols('A z v')
C3=2*I*(A*A+1)
assert s.diff(C3,A).subs(A,0)==0
# r1/r2 raised, b1/b2 bottom.
def K(r1,r2,b1,b2):
    return (1/b1+1/b2)/((r1-r2)**2*(b1-b2)**2)
LL=K(I,z,-I,v); RR=K(-I,v,I,z)
LR=K(I,v,-I,z); RL=K(-I,z,I,v)
avg=s.factor((LL+RR+LR+RL)/4)
expected=(1/z+1/v)/4*(1/((I-z)**2*(-I-v)**2)+1/((I-v)**2*(-I-z)**2))
assert s.factor(avg-expected)==0
assert s.factor(avg.subs({z:-v,v:-z},simultaneous=True)+avg)==0
# Actual local OPE h-independent pure scalar × A (cross) signs:
g,R,C=s.symbols('g R C',positive=True)
JA_NS=-I*s.pi/2
P=-2/C
j_W=-R/4
contact=s.simplify((j_W*P*JA_NS).subs(C,s.pi**3/g))
assert s.simplify(contact+I*g*R/(4*s.pi**2))==0
# U,V real component and diagonal UV combination (cross cancels).
Maa,Mdd,Mda,Mad=s.symbols('Maa Mdd Mda Mad')
UV=s.expand((s.Matrix([1,-I]).T*s.Matrix([[Maa,Mad],[Mda,Mdd]])*s.Matrix([1,I]))[0]/2)
assert s.simplify(UV.subs(Mda,Mad)-(Maa+Mdd)/2)==0
print('D388 cross rotation, odd triplets, mixed-A angular, pure-A reflection and one-sided normalization checks pass.')
# Independent numerical tangent RR×RR spin/ghost referee. Construct second
# half-charge by the vector constraint instead of enumerating all 16² pairs.
from itertools import product
from fractions import Fraction as Fr
half=Fr(1,2)
weights=[tuple(half*x for x in si) for si in product((1,-1),repeat=5)
         if si.count(-1)%2==0]
def rr_pair(j,sign):
    return [(A,tuple(A[i] if i==j else -A[i] for i in range(5)))
            for A in weights if A[j]==sign*half]
def dotf(a,b):return sum(i*j for i,j in zip(a,b))
def c_exp(a,b):return sum(a[i]*b[j] for i in range(5) for j in range(i))
def spin_numeric(roots,j,sign,sig):
    pts=[r*r for r in roots]
    op=(sig*half,sig*half,Fr(0),Fr(0),Fr(0))
    inv=tuple(-p for p in op)
    total=m.mpc(0)
    for A,B in rr_pair(j,sign):
        for C,D in rr_pair(j,-sign):
            weights4=(A,B,C,D)
            seq=(op,*weights4,inv)
            phase=sum(c_exp(seq[i],seq[l]) for i in range(6) for l in range(i+1,6))
            phase-=c_exp(A,B)+c_exp(C,D)+c_exp(op,inv)
            val=m.exp(1j*m.pi*m.mpf(phase.numerator)/phase.denominator)
            val*=(-4*B[0]*B[1])*(-4*D[0]*D[1])
            for i in range(4):
                exp=2*dotf(op,weights4[i])
                val*=roots[i]**(m.mpf(exp.numerator)/exp.denominator)
                for l in range(i+1,4):
                    exp=dotf(weights4[i],weights4[l])-Fr(1,4)
                    assert exp.denominator==1
                    val*= (pts[i]-pts[l])**exp.numerator
            total+=val
    return total
def rn(roots):
    u,v,x,y=roots
    return (-2*(u*v+x*y)*(4*(u*v+x*y)**2-(u-v)**2*(x-y)**2)/
            (u*v*x*y*(u+v)*(x+y)*((x*x-u*u)*(y*y-u*u)*(x*x-v*v)*(y*y-v*v))))
def rd(roots):
    u,v,x,y=roots
    return (4*(u-v)*(x-y)*(u*u*v*v+u*u*x*y+u*v*(x*x+2*x*y+y*y)+v*v*x*y+x*x*y*y)/
            (u*v*x*y*(u+v)*(x+y)*((x*x-u*u)*(y*y-u*u)*(x*x-v*v)*(y*y-v*v))))
for theta,phi,rho in [(m.mpf('.8'),m.mpf('1.45'),m.mpf('.65')),
                      (m.mpf('2.2'),m.mpf('.7'),m.mpf('1.35'))]:
    u=m.exp(1j*theta/2); v=u.conjugate()
    x=m.sqrt(rho)*m.exp(1j*phi/2); y=x.conjugate()
    rs=(u,v,x,y)
    for j in range(5):
        for sig in (1,-1):
            value=(spin_numeric(rs,j,sig,1)+spin_numeric(rs,j,sig,-1))/2
            ref=rn(rs) if j<2 else rd(rs)
            assert abs(value-ref)<m.mpf('1e-32')*max(1,abs(ref))
    # closed RR pair collision and tangent trace ratio
    x=u*m.sqrt(1+m.mpf('1e-10')); y=x.conjugate()
    residue=rn((u,v,x,y))*(u*u-x*x)*(v*v-y*y)
    pcol=32/((u-v)**2*(u+v)**2)
    trace=pcol*(6-2*m.cos(theta))/8
    assert abs(residue-trace)<m.mpf('1e-6')
    expected=-1/m.sin(theta/2)**2-2/m.cos(theta/2)**2
    assert abs(trace-expected)<m.mpf('1e-35')
# Exact symmetric angular Laurent finite parts of collision residue.
tt,dd=s.symbols('tt dd',positive=True)
Fref=2*s.cot(tt/2)-4*s.tan(tt/2)
assert s.simplify(s.trigsimp((s.diff(Fref,tt)+1/s.sin(tt/2)**2+2/s.cos(tt/2)**2).subs({s.tan(tt/2):s.sin(tt/2)/s.cos(tt/2),s.cot(tt/2):s.cos(tt/2)/s.sin(tt/2)})))==0
assert s.limit(Fref.subs(tt,s.pi-dd)-Fref.subs(tt,dd)+12/dd,dd,0)==0
print('Independent numerical RR ND/DD spin enumeration, tangent closed trace and symmetric FP pass.')
# Neutral O_N massive trace / actual nonzero traceless projection at k=0.
PN=s.diag(*([1]*4+[0]*6)); ident=s.eye(10)
PTL=PN-s.Rational(2,5)*ident
assert s.trace(PTL)==0
assert s.trace(PTL*PTL)==s.Rational(12,5)
assert s.trace(PN*PTL)==s.Rational(12,5)
# Normalize G_N/2 with G_N norm^2=4, G_D norm^2=6.
nTL=s.Rational(3,10)**2*4+s.Rational(1,5)**2*6
nTrace=s.Rational(1,5)**2*10
assert (nTrace,nTL)==(s.Rational(2,5),s.Rational(3,5))
assert nTL+nTrace==1
# On a D3 massive shell with momentum along one tangent time direction,
# the spatial projection has ND rank3 in the transverse 9 dimensions.
PN9=s.diag(*([1]*3+[0]*6)); H9=PN9-s.eye(9)/3
assert s.trace(H9)==0 and s.trace(H9*H9)==2
# Pure DD screen/mixed cubic matrix pairing; generic traces 2/6 or 4/4.
for TN,TD in [(2,6),(3,5),(4,4)]:
    pure_full=s.Rational(TN,2)
    trace_piece=s.Rational(1,5)*(TN+TD)
    tl_piece=s.Rational(TN,2)-s.Rational(1,5)*(TN+TD)
    assert trace_piece+tl_piece==pure_full and tl_piece!=0
# Dual BPZ ghost factor nonzero and has expected weight-one two-point scaling.
z,w=s.symbols('z w',nonzero=True)
bc=-(z-w)**2; phi=1/(z-w); matter=1/(z-w)**3
assert s.simplify(bc*phi*matter+1/(z-w)**2)==0
print('Neutral massive O_N trace/TL, nonzero BPZ dual and proper massive projector tests pass.')
# Mixed-ray closed collision: p=A(n+i d), k=B(n−i d), mutual eight-screen.
# Explicit Euclidean Clifford matrices, no physical inverse momentum used.
sx=s.Matrix([[0,1],[1,0]])
sy=s.Matrix([[0,-s.I],[s.I,0]])
sz=s.diag(1,-1)
id2=s.eye(2)
gam=[]
for idx in range(5):
    factors=[sz]*idx+[sx]+[id2]*(4-idx)
    gam.append(s.kronecker_product(*factors))
    factors=[sz]*idx+[sy]+[id2]*(4-idx)
    gam.append(s.kronecker_product(*factors))
A,B=s.symbols('A B',nonzero=True)
Pslash=A*(gam[0]+s.I*gam[4]); Kslash=B*(gam[0]-s.I*gam[4])
assert s.simplify(Pslash*Pslash)==s.zeros(32)
assert s.simplify(Kslash*Kslash)==s.zeros(32)
screen=[j for j in range(10) if j not in (0,4)]
cliff=s.zeros(32)
for j in screen:cliff+=Pslash*gam[j]*Kslash*gam[j]*Pslash
assert s.simplify(cliff+32*A*B*Pslash)==s.zeros(32)
# Relative translation derivative of the actual ordinary RR lower disk
# includes both classical phase and normal endpoint finite part.
ph,ze,Q,kk,alp=s.symbols('phi zeta Q kparallel alpha',real=True)
lower=s.exp(s.I*ze*ph/s.pi)*(kk+s.I*ze/(s.pi*alp)*s.tan(ph/2))
assert s.simplify(s.diff(lower,ze).subs(ze,0)-s.I*(kk*ph/s.pi+s.tan(ph/2)/(s.pi*alp)))==0
# Pure angular logarithm FP in the direct D348 collar δ=π−φ.
delta=s.symbols('delta',positive=True)
primitive=-2*s.log(s.cos(ph/2))
assert s.limit(primitive.subs(ph,s.pi-delta)+2*s.log(delta),delta,0)==2*s.log(2)
print('Mixed-ray closed RR fusion Clifford numerator and translation-source caveat checks pass.')

# Mixed mutual screen common displacement phase: tangent and normal parts
# of k·ell cancel exactly; using only the normal displacement is wrong.
An,Bn=s.symbols('An Bn',nonzero=True)
pvec=s.Matrix([An,s.I*An]); kvec=s.Matrix([Bn,-s.I*Bn])
ell=kvec/(pvec.dot(kvec))
assert s.simplify(kvec.dot(ell))==0
assert s.simplify(kvec[0]*ell[0]-Bn/(2*An))==0
assert s.simplify(kvec[1]*ell[1]+Bn/(2*An))==0
print('Full mixed mutual-screen common displacement phase contraction passes.')
