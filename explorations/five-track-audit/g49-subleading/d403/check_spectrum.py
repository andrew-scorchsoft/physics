"""Exact algebraic BCC weight, chiral matrix, raw-map/determinant checks for D403."""
import sympy as s

h,J,ga,z,v,r,eta=s.symbols("h J gamma z v r eta", real=True)
B,P,Q,D=s.symbols("B P Q D", real=True)
nu=s.symbols("nu",real=True)
b=nu*(1-nu)/2
assert s.simplify(b+nu**2/2-nu/2)==0
assert s.simplify(b+(nu-1)**2/2-(1-nu)/2)==0
assert s.simplify(b+(nu-s.Rational(1,2))**2/2-s.Rational(1,8))==0
nu1=s.Rational(1,2)+J; nu2=s.Rational(1,2)-J
assert s.simplify(nu1/2+(1-nu2)/2-s.Rational(1,2)-J)==0
assert s.simplify((1-nu1)/2+nu2/2-s.Rational(1,2)+J)==0
print("exact NS split and R twist weight: PASS")

# Direct T-dual Wilson vs original geometric energy
alpha,dx,R,n=s.symbols("alpha dx R n", positive=True)
theta=dx/R
p=theta/(2*s.pi)/(alpha/R)
assert s.simplify(alpha*p**2-dx**2/(4*s.pi**2*alpha))==0
# local-coordinate BPZ pairing and normalized-current two-point exponent
rho=s.symbols("rho", positive=True)
assert s.simplify(s.diff(rho**h,h).subs(h,0)-s.log(rho))==0
print("T-dual separation and local BCC pairing slope: PASS")

# Explicit Spin(6) complex chiral alternating matrix
xs=s.symbols("x1:7",real=True)
a=xs[0]+s.I*xs[1]; b_=xs[2]+s.I*xs[3]; c=xs[4]+s.I*xs[5]
ac=s.conjugate(a); bc=s.conjugate(b_); cc=s.conjugate(c)
M=s.Matrix([[0,a,b_,c],[-a,0,cc,-bc],[-b_,-cc,0,ac],[-c,bc,-ac,0]])
hs=sum(x*x for x in xs)
assert (M*M.conjugate().T-hs*s.eye(4)).applyfunc(s.simplify)==s.zeros(4)
pf=M[0,1]*M[2,3]-M[0,2]*M[1,3]+M[0,3]*M[1,2]
assert s.expand(pf-hs)==0
assert s.expand((2*s.I*M).det()-16*hs**2)==0
print("explicit R chiral pairing and determinant: PASS")

# H raw and two field-frame factors, through total quadratic degree
eps=s.symbols("eps")
H=h+ga*h*h
for sig in [-1,1]:
    K=s.expand((H+sig*J)*(1+z*h+sig*v*J))
    series=s.series(K.subs({h:eps*h,J:eps*J}),eps,0,3).removeO().subs(eps,1)
    assert s.expand(series-(h+sig*J+(ga+z)*h*h+sig*(z+v)*h*J+v*J**2))==0
    threshold_h=J-ga*J**2
    assert s.series((threshold_h+ga*threshold_h**2-J),J,0,3).removeO()==0
# physical fixture nonzero raw h², identical zero locations
for sig in [-1,1]:
    exact=(h+sig*J)*(1+2*h+sig*3*J)
    assert exact.subs(h,-sig*J)==0
    assert s.expand(exact).coeff(h,2)==2
    assert s.expand(exact).coeff(J,2)==3
print("joined raw slope and separate threshold calibration: PASS")

# Independent expansion of determinant and Jacobians to relative order h.
q=s.symbols("q")
# Scale the individual J by a formal j*h and h perturbation.
j=s.symbols("j",real=True)
kp=h+J+B*h*h+P*h*J+Q*J**2
km=h-J+B*h*h-P*h*J+Q*J**2
det_ratio=((1+eta*h)*(h+D*h*h)**2/(kp*km)).subs(J,j*h)
slope=s.simplify(s.diff(s.cancel(det_ratio),h).subs(h,0)*(1-j*j))
expected=eta+2*D-2*(B+(Q-P)*j*j)/(1-j*j)
assert s.simplify(slope-expected)==0
# Read q^n directly and compute geometric radial weights by differentiation.
slope_unnorm=(eta+2*D)/(1-q)-2*(B+(Q-P)*q)/(1-q)**2
for n_ in range(7):
    Ln=s.simplify(s.diff(slope_unnorm,q,n_).subs(q,0)/s.factorial(n_))
    assert s.simplify(Ln-(eta+2*(D-B)+2*n_*(P-B-Q)))==0
def lap(f): return 4*h*s.diff(f,h,2)+12*s.diff(f,h)
rows=[]
for n_ in [2,3,4]:
    lead=h**(-2*n_)
    pert=h**(1-2*n_)
    weight=s.simplify(lap(lap(pert))/(h*lap(lap(lead))))
    assert weight==s.Rational(2*n_-3,2*n_+1)
    rows.append(weight*(eta+2*(D-B)+2*n_*(P-B-Q)))
functional=s.simplify(3*(5*rows[0]-7*rows[1]+3*rows[2]))
assert s.simplify(functional-(4*B-2*D-2*P+2*Q-eta))==0
# Complex NS versus Grassmann R inverse Jacobian at simultaneous J=j*h.
measure=(1+z*h+v*j*h)*(1+z*h-v*j*h)/(1+r*h)**4
assert s.simplify(s.diff(measure,h).subs(h,0)-(2*z-4*r))==0
assert s.simplify(functional.subs({B:ga+z,D:ga+2*r,P:z+v,Q:v,eta:2*z-4*r})-2*ga)==0
print("extended D402 determinant and all wavefactor Jacobian cancellation: PASS")

# Exact coordinate pullback including finite curvature of radial variable.
U=s.symbols("U",positive=True)
f=U**3+s.Rational(3,7)*U**(-2)+J**2/(U+1)
def lapU(f): return 4*U*s.diff(f,U,2)+12*s.diff(f,U)
def transported(f):
    Hp=s.diff(H,h); Hpp=s.diff(H,h,2)
    return 4*H/Hp**2*s.diff(f,h,2)+(12/Hp-4*H*Hpp/Hp**3)*s.diff(f,h)
assert s.simplify(transported(f.subs(U,H))-lapU(f).subs(U,H))==0
# Exact six-dimensional radial Jacobian for χ_g=sqrt(1+γh)χ
w=s.sqrt(1+ga*h)
measure6=w**5*(w+2*h*s.diff(w,h))
assert s.simplify(s.diff(measure6,ga).subs(ga,0)-4*h)==0
coeff2=s.series(4*H/s.diff(H,h)**2,ga,0,2).removeO()
coeff1=s.series(12/s.diff(H,h)-4*H*s.diff(H,h,2)/s.diff(H,h)**3,ga,0,2).removeO()
assert s.expand(coeff2-(4*h-12*ga*h*h))==0
assert s.expand(coeff1-(12-32*ga*h))==0
print("exact radial pullback and six-dimensional geometry Jacobian: PASS")

# Independently check companion regular-heavy coefficient as a symbolic power series.
t,A,e,Rw,m=s.symbols("t A e Rw m",real=True)
K=(t+m)*(1+A*(t+m))
assert K.subs(t,-m)==0 and s.diff(K,t).subs(t,-m)==1
G=1/(t+m)+Rw/(t+m+e)
Kheavy=s.cancel(1/G)
assert s.cancel((Kheavy.subs(t,0)-m)+m*m*Rw/(e+m*(1+Rw)))==0
assert s.cancel(s.diff(Kheavy,t).subs(t,-m)-1)==0
print("independent pole-residue/positive-heavy sign check: PASS")
