import sympy as s
r,t,u,w,b,alpha=s.symbols('r t u w b alpha',nonzero=True,real=True)
# Ordered bc and eta-xi factors for full coordinate/vertical form.
# Translation and D radius residue signs from parity ordering.
c0cp=-b*b; eta=1/b**2
assert -c0cp*eta==1 # μ descent regroup 5 odd
assert s.factor(r*b*(r-b)*eta-r*(r-b)/b)==0 # D radius extra b0 minus/regroup 7 odd
q=s.symbols('q',nonzero=True); xi=r*r*(1/b-1/q)
assert s.diff(xi,b)==-r*r/b**2
# Verify actual full form transforms covariantly, not merely its fixed horizontal term.
M=2*r*u/(2*u+r-2); dlog_M0=1/r-1/(r-2)
assert s.factor(1+r*(r-M)/M*dlog_M0-r*r/M**2*s.diff(M,r))==0
tr=(r-2)/(2*(r-1)); kprod=4*(r-1)**2/r**2
# K_r=1/((r-2)(r-1)), primaries a_A a_J get this product of M' factors.
assert s.factor(kprod/( (r-2)*(r-1))*(r*(r-2)/(2*u)) - 1/((1-tr)*u))==0
assert s.factor(kprod/( (r-2)*(r-1))*(-r*r/M**2*s.diff(M,u)) + 1/((1-tr)*u*u))==0
# Sew actual B.1 f2 nodes; r now denoted q/(4 alpha^2) (distinct from previous moving position).
f1=lambda w:2*w/(2*alpha+w);f2=lambda w:(2*alpha+w)/(2*alpha-w);f3=lambda w:(w-2*alpha)/(2*w)
inv=lambda v:2*alpha*(v-1)/(v+1);T=lambda v:1-(1-r)/((1+r)*v);TG=lambda v:4*r/((1+r)*(v*r-v+r+1)); tL=4*r/(1+r)**2
assert s.factor(T(f2(-4*alpha**2*r/inv(u)))-TG(u))==0
g=[TG(f3(w)),TG(f1(w)),T(f3(w)),-1/T(f1(w))]
a0,a1,a2,a3=[s.factor(s.diff(s.cancel(g0),w).subs(w,0)) for g0 in g]
assert all(s.factor(v-w0)==0 for v,w0 in zip([a0,a1,a2,a3],[-4*r/(alpha*(r-1)*(r+1)),-4*r*(r-1)/(alpha*(r+1)**3),-(r-1)/(alpha*(r+1)),-(r+1)/(alpha*(r-1))]))
W=s.factor(a1*a2/(1-tL)); assert s.factor(W-tL/alpha**2)==0
# Exact right map, local radii as cyclic shift and inverse chart.
assert all(s.factor(v-w0)==0 for v,w0 in zip([a1/tL,tL*a2,tL*a3,a0/tL],[a2,a1,a0,a3]))
assert s.factor(a1*a0/tL-W)==0
# True contour means are Laurent constants outside |2 alpha r|, not values at seam centers.
Rleft=s.factor(1/T(f2(w)));assert s.factor(Rleft-(1+r)/2*(w+2*alpha)/(w+2*alpha*r))==0
Rright=s.factor(1/(1-tL/T(f2(w))));assert s.factor(Rright-(1+r)/(1-r)*(w+2*alpha*r)/(w-2*alpha*r))==0
A_R=s.factor(s.limit(Rleft,w,s.oo));A_right=s.factor(s.limit(Rright,w,s.oo));A_N=s.factor(sum(1/TG(v) for v in [-1,s.Rational(1,2),2])/3)
assert s.factor(A_R-(1+r)/2)==0 and s.factor(A_right-(1+r)/(1-r))==0
assert s.factor(A_N-(1+r)*(1+3*r)/(8*r))==0
assert s.factor(a0*(A_N-A_R)-1/(2*alpha))==0
F_left=s.factor(W*(A_R*s.diff(a0,r)/a0+s.diff(A_R,r)))
assert s.factor(F_left-2/(alpha**2*(1-r*r)))==0
assert s.factor(W*(A_N*s.diff(a0,r)/a0+s.diff(A_N,r))-F_left)==0
assert s.factor(W*(A_right*s.diff(a2,r)/a2+s.diff(A_right,r)))==0
# The compact one-PCO orbit (four cyclic placements with the actual t-dependent maps).
orb=[s.Integer(-1),2-t,2*t/(1+t),t/2];A_c=s.factor(sum(1/v for v in orb)/4)
assert s.factor(A_c-(-s.Rational(1,8)+1/(4*(2-t))+5/(8*t)))==0
r0=s.symbols('r0',positive=True);t0=tL.subs(r,r0); R=(1+r0)/(alpha*(1-r0));W0=t0/alpha**2
F_c=s.factor(R**2*t*(1-t)*(A_c/t+s.diff(A_c,t)))
assert s.factor(F_c-R**2*(1-t)*(-s.Rational(1,8)+1/(2*(2-t)**2)))==0
assert s.factor(R**2*t0*(1-t0)-W0)==0
AL=A_R.subs(r,r0);AN=A_N.subs(r,r0);AR=A_right.subs(r,r0)
E_L_R=s.factor(W0*(A_c.subs(t,t0)-AL));E_L_N=s.factor(W0*(A_c.subs(t,t0)-AN));E_R=s.factor(W0*(AR-A_c.subs(t,1-t0)))
# Piecewise glued chain has these explicit vertical endpoint moves.
I_L=s.log((1+r0)/(1-r0))/alpha**2
F_prim=t*t/16-t/8-s.log(2-t)/2-1/(2*(2-t))
assert s.factor(s.diff(F_prim,t)-F_c/R**2)==0
I_C=R**2*(F_prim.subs(t,1-t0)-F_prim.subs(t,t0))
I_R=I_L+I_C+E_L_R+E_R;I_N=I_L+I_C+E_L_N+E_R
Rclosed=(5+2*r0-27*r0*r0)/(16*alpha**2*(1-r0)**2)+I_L-R**2/2*s.log((1+t0)/(2-t0))
rational_prim=R**2*(t*t/16-t/8-1/(2*(2-t)))
assert s.factor(rational_prim.subs(t,1-t0)-rational_prim.subs(t,t0)+E_L_R+E_R-(5+2*r0-27*r0*r0)/(16*alpha**2*(1-r0)**2))==0
# Compact log endpoint difference combines on the real interval 0<t0<1/2.
assert s.factor(I_R-I_N-(1-r0)/(2*alpha**2*(1+r0)))==0
# For 0<r0<=1/36, compact F and left F positive; right tail exactly zero.
# The smaller left jump is positive and the right jump positive by rational sign bounds.
numL=7*r0**4+6*r0**3-2*r0**2+6*r0-1
numR=7*r0**4+42*r0**3+38*r0**2-6*r0-1
assert 7/s.Integer(36)**4+6/s.Integer(36)**3+6/s.Integer(36)<1
assert 7/s.Integer(36)**4+42/s.Integer(36)**3+38/s.Integer(36)**2<1
assert s.factor((A_c.subs(t,t0)-AN)+numL/(32*r0*(r0*r0+1)))==0
assert s.factor((AR-A_c.subs(t,1-t0))+numR/(4*(r0-1)**2*(r0*r0+6*r0+1)))==0
print('PASS smooth vertical covariance, B.1 true R/NS tail PCO/radii, circular vertical joins and exact positive complete L1 lower coefficients')
for al in (3,5,8):
 sub={alpha:al,r0:s.Rational(1,4*al*al)}
 print(al,s.N(Rclosed.subs(sub),30),s.N(I_N.subs(sub),30))
