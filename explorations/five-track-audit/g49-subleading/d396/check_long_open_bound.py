"""D396 finite projected Schur residue, cut matching and adversarial checks."""
import itertools
import sympy as s
import mpmath as mp

h,N,k,c,beta=s.symbols('h N k c beta', positive=True)
x,y,z=s.symbols('x y z')
I=s.I
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
E=s.eye(2)
J=s.Matrix([x,y,z])
F=sum((p*j for p,j in zip(pauli,J)),s.zeros(2))
J2=x*x+y*y+z*z
assert s.expand((h*E-F).det())==h*h-J2
r=s.symbols('r',positive=True)
g=s.diag(s.Matrix([[0,2*r],[-2*r,0]]),s.Matrix([[0,2*r],[-2*r,0]]))
assert g*g==-4*r**2*s.eye(4)
assert g.det()==16*r**4
# SWY: two complex NS modes, four first-order R modes whose squared determinant has half weight.
assert s.simplify(16*r**4/(r**4))==16
assert s.expand((-g*g/4).det())==r**8

# Body determinant factorization / formal nilpotent theta-eight remainder.
eta=s.symbols('eta')
K=h*E-F+eta*J2*E
D=s.expand(K.det())
assert s.expand(D-(h*h-J2+2*eta*h*J2+eta**2*J2**2))==0
assert s.expand(s.rem(s.diff(D,eta).subs(eta,0),h*h-J2,h)-2*h*J2)==0
# - log det's eta-J² coefficient is -2/h.
assert s.series((-s.diff(D,eta)/D).subs({eta:0,y:0,z:0}),x,0,4).coeff(x,2)==-2/h

# Actual leading SWY doublet with an analytic covariant source-dependent fibre frame.
# Body trace weight A(h), light-light seagull U and Schur residue A'(0)-B(0).
a=s.Matrix([1,2,3]); b=s.Matrix([2,-1,1])  # non-orthogonal pair
Ja=sum((p*j for p,j in zip(pauli,a)),s.zeros(2))
Jb=sum((p*j for p,j in zip(pauli,b)),s.zeros(2))
dot=(a.dot(b))
Kframe=(E+beta*(x*Ja+y*Jb))*(h*E-x*Ja-y*Jb)
V1=Kframe.diff(x).subs({x:0,y:0}); V2=Kframe.diff(y).subs({x:0,y:0})
U=Kframe.diff(x,y).subs({x:0,y:0})
A=s.expand(s.trace(V1*V2)); B=s.expand(s.trace(U))
assert s.simplify(A-2*dot*(1-beta*h)**2)==0
assert B==-4*beta*dot
assert s.simplify(s.diff(A,h).subs(h,0)-B)==0
assert s.simplify(s.trace(V1*V2)/h**2-s.trace(U)/h-2*dot*(1/h**2+beta**2))==0

# Bounded total-time cut and independent-line cuts are different.
L=s.symbols('L',positive=True)
total=s.exp(-L*h)*(1+L*h)/h**2
both=s.exp(-2*L*h)/h**2
mixed=2*s.exp(-L*h)*(1-s.exp(-L*h))/h**2
short=(1-s.exp(-L*h))**2/h**2
assert s.simplify(both+mixed+short-1/h**2)==0
assert s.series(total,h,0,1).removeO().coeff(h,-1)==0
assert s.series(both,h,0,1).removeO().coeff(h,-1)==-2*L
assert s.series(mixed,h,0,1).removeO().coeff(h,-1)==2*L
# In the covariant frame example the critical x-profile is nonzero pointwise,
# but its weighted moment vanishes. A diagonal cut leaves equal/opposite tail.
T=s.symbols('T',real=True)
Aprime=s.diff(A,h).subs(h,0)
assert s.integrate(s.exp(-T)*(Aprime*T-B),(T,0,s.oo))==0
tail=s.integrate(s.exp(-T)*(Aprime*T-B),(T,c,s.oo))
assert s.simplify(tail-Aprime*c*s.exp(-c))==0

# Mixed heavy flight: degenerate heavy levels and noncommuting source maps.
H=s.diag(h,h,h+N,h+N)
C=s.Matrix([[1,2],[0,1]])
D0=s.Matrix([[0,1],[3,-1]])
def skew(B):
    return s.BlockMatrix([[s.zeros(2),B],[-B.T,s.zeros(2)]]).as_explicit()
G1,G2=skew(C),skew(D0)
def comm(A,B): return A*B-B*A
V1,V2=comm(G1,H),comm(G2,H)
U=(comm(G1,V2)+comm(G2,V1))/2
def trace_response(U):
    return s.simplify(s.trace(H.inv()*V1*H.inv()*V2)-s.trace(H.inv()*U))
assert trace_response(U)==0
cross=s.trace(V1[:2,2:]*V2[2:,:2]+V2[:2,2:]*V1[2:,:2])
S=s.simplify(s.trace(U[:2,:2])-cross/(h+N))
assert S.subs(h,0)==0
bad=trace_response(s.zeros(4))
assert s.simplify(s.limit(h*bad,h,0)-cross/N)==0
assert cross!=0
# Separating the heavy inverse into two windows doesn't change the contact.
Rplus=s.exp(-L*(N+h))/(N+h)
Rminus=(1-s.exp(-L*(N+h)))/(N+h)
assert s.simplify(Rplus+Rminus-1/(N+h))==0
assert s.simplify(s.trace(U[:2,:2])-cross*Rminus-cross*Rplus-S)==0

# Exact matrix series: unordered labels but ordered products, a noncommuting
# two-mode kernel with pair contacts, all squarefree terms through four labels.
full=15
def pmul(p,q):
    out={}
    for i,A in p.items():
        for j,B in q.items():
            if i&j: continue
            M=A*B
            if (i|j) in out: out[i|j]+=M
            else: out[i|j]=M
    return {i:(A.applyfunc(s.cancel) if isinstance(A,s.MatrixBase) else s.cancel(A)) for i,A in out.items()}
def padd(p,q):
    out=p.copy()
    for i,A in q.items(): out[i]=(out[i]+A if i in out else A)
    return out
Kpoly={0:h*E,1:pauli[0],2:pauli[2],4:pauli[1],8:pauli[0]+pauli[2],3:E,12:2*E}
delta={i:A/h for i,A in Kpoly.items() if i}
log={}; power={0:E}
for order in range(1,5):
    power=pmul(power,delta)
    log=padd(log,{i:s.expand((-1)**order*s.trace(A)/order) for i,A in power.items()})
exp_log={0:s.Integer(1)}; power_s={0:s.Integer(1)}
for order in range(1,5):
    power_s=pmul(power_s,log)
    exp_log=padd(exp_log,{i:A/s.factorial(order) for i,A in power_s.items()})
elem=lambda a,b:{i:A[a,b] for i,A in Kpoly.items()}
det=padd(pmul(elem(0,0),elem(1,1)),{i:-A for i,A in pmul(elem(0,1),elem(1,0)).items()})
det={i:s.expand(A/h**2) for i,A in det.items()}
assert det[0]==1
unit={i:-A for i,A in det.items() if i}
inv={0:s.Integer(1)}; power_s={0:s.Integer(1)}
for order in range(1,5):
    power_s=pmul(power_s,unit)
    inv=padd(inv,power_s)
assert all(s.simplify(inv.get(i,0)-exp_log.get(i,0))==0 for i in range(full+1))

# Joint h,T and moving-momentum diagnostic: z=o(h) alone doesn't preserve the slope.
q=s.symbols('q',positive=True)
assert s.simplify(s.limit(h*((h+q*h*h)**-2-h**-2),h,0)+2*q)==0

# Independent high-precision heat integrations for the mixed pole and the frame x-profile.
mp.mp.dps=35
for hh,nn in [(mp.mpf('0.03'),mp.mpf('.5')),(mp.mpf('.001'),mp.mpf('2'))]:
    val=mp.quad(lambda u: (mp.exp(-hh*u)-mp.exp(-(hh+nn)*u))/nn,[0,1,10,1/hh,mp.inf])
    assert abs(val*hh*(hh+nn)-1)<mp.mpf('1e-25')
    # gapped flight with nonzero endpoint still gives a constant normalised weight.
    assert abs(hh*val-1/(hh+nn))<mp.mpf('1e-25')
for cc in [.3,1,3]:
    val=mp.quad(lambda u:(1-u)*mp.exp(-u),[cc,mp.inf])
    assert abs(val+cc*mp.exp(-cc))<mp.mpf('1e-25')
# Heavy-only exponential sum versus the divergent short-flight mixed sum, with a stub.
for ll in [.01,.3,2]:
    ll=mp.mpf(str(ll))
    m=int(mp.ceil(80/ll))
    ss=mp.fsum(mp.exp(-ll*n)/n for n in range(1,m+1))
    gap= -mp.log(1-mp.exp(-ll))-ss
    tailbound=mp.exp(-ll*(m+1))/((m+1)*(1-mp.exp(-ll)))
    assert abs(gap)<=tailbound+mp.mpf('1e-32')
print("SWY doublet/R normalization, nilpotent remainder, covariant frame, independent cuts, mixed Schur, four-label log series and joint Laplace checks PASS")
