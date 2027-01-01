"""Independent exact referee of D396 OPEN-GROUND; does not import author's check."""
import sympy as s
I=s.I
sx,sy,sz=s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)
ident=s.eye(2)
h,m,bi,bj,c,x,y=s.symbols("h m bi bj c x y",nonzero=True)
a=s.symbols("a0:3"); b=s.symbols("b0:3")
A=sum((a[i]*p for i,p in enumerate((sx,sy,sz))),s.zeros(2))
B=sum((b[i]*p for i,p in enumerate((sx,sy,sz))),s.zeros(2))
P=sum(a[i]*b[i] for i in range(3))
K=h*(1+m*h)*ident-x*(1+bi*h)*A-y*(1+bj*h)*B+x*y*c*P*ident
det=K.det()
at0={x:0,y:0}
# First derivatives of det vanish, so -d_x d_y log det = -det_xy/det_0.
pair=s.cancel(-s.diff(det,x,y).subs(at0)/det.subs(at0))
expected=2*P*((1+bi*h)*(1+bj*h)/(h*h*(1+m*h)**2)-c/(h*(1+m*h)))
assert s.simplify(pair-expected)==0
res=s.simplify(s.limit(h*(pair-2*P/h**2),h,0))
assert s.expand(res-2*P*(bi+bj-2*m-c))==0
# Leading field redefinition of contact, leg and kinetic coefficients.
al,b1,b2=s.symbols("alpha beta_i beta_j")
assert s.expand((bi+bj-2*m-c).subs({m:2*al,bi:2*al-2*b1,bj:2*al-2*b2,c:-2*(b1+b2)}))==0

# General complex transverse pair, independent of the original null basis.
p,q,r,t=s.symbols("p q r t")
A=s.Matrix([[0,p],[q,0]])
B=s.Matrix([[0,r],[t,0]])
P=s.trace(A*B)/2
d,bt,bb,ut,ub,ct,cb=s.symbols("d bt bb ut ub ct cb")
def schur_pair(bl,ul,cl):
    VA=-(1+bl*h)*A-ul*h*(sz*A-A*sz)
    VB=-(1+bl*h)*B-ul*h*(sz*B-B*sz)
    return cl*P-(VA[0,1]*VB[1,0]+VB[0,1]*VA[1,0])/(2*h*(1+d*h))
delta=s.simplify(s.limit(schur_pair(bt,ut,ct)-schur_pair(bb,ub,cb),h,0))
assert s.simplify(delta-P*(ct-cb-2*(bt-bb)))==0
# Actual null transverse triplets use σx±iσy, P=2; finite difference -4(a_H+eps2).
aH,eps2,bodd=s.symbols("a_H eps2 b_odd")
assert s.simplify(delta.subs({p:2,q:0,r:0,t:2,bt:bb+aH,ct:cb-2*eps2})+4*(aH+eps2))==0
S1=2*aH+(2*bodd+6*eps2)/7
Iinv=eps2-bodd-3*aH
assert s.simplify(4*(aH+eps2)-s.Rational(7,2)*S1-Iinv)==0

# Schur congruence identity even for explicitly source-dependent maps.
# Rational fixed flux bias fixture; source dependent fibre mixing.
K=s.Matrix([[x*y*3,-2*x-3*y],[-4*x+5*y,7+11*x]])
U=s.Matrix([[1+x,2*y],[3*x,2+y]])
V=s.Matrix([[3-y,4*x],[2*y,1+x]])
Kp=U*K*V
S=s.cancel(K.det()/K[1,1])
Sp=s.cancel(Kp.det()/Kp[1,1])
factor=s.cancel(U.det()*V.det()*K[1,1]/Kp[1,1])
assert s.cancel(Sp-factor*S)==0
assert S.subs(at0)==0 and s.diff(S,x).subs(at0)==0 and s.diff(S,y).subs(at0)==0
assert s.simplify(s.diff(Sp,x,y).subs(at0)-factor.subs(at0)*s.diff(S,x,y).subs(at0))==0
# A joint-scaling obstruction: fixed-h coefficient at J0=0 misses a finite
# pair remainder at bias, if compact regularity in both h and J0 is dropped.
J0,kappa=s.symbols("J0 kappa")
rem=kappa*J0**2/h**2
assert rem.subs(J0,0)==0 and s.limit(rem.subs(J0,h),h,0)==kappa
# Odd θ maximum left spin for Λ^r(2⊗4), no bias undotted spin indices.
for r in (1,3,5,7):
    Lmax=min(r,8-r)
    assert Lmax<=3
    Rmax=Lmax-2
    if Rmax>=0: assert (Lmax+Rmax)//2<=2
print("Generic Pauli log determinant / frame invariance; arbitrary transverse Schur Hessian; D395 reduction; source-dependent congruence and joint-bias negative control: PASS")
