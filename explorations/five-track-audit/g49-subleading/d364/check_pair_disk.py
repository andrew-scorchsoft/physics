"""D364 exact algebra checks of actual NSNS pair disk benchmarks.

Uses Stieberger 0907.2211 Eqs (5.25)-(5.27),(5.37); does NOT recompute F1
worldsheet integrals or an actual D3 four-photon weighted winding sum.
"""
import sympy as sp
I=sp.I
m,ell=sp.symbols('m ell',positive=True)
eta5=sp.diag(-1,1,1,1,1)
def dot(x,y,e=eta5):
    return sp.simplify((x.T*e*y)[0])
# Exact 10D massless graviton factorization; all momenta tangent to D4.
p=ell*sp.Matrix([1,1,1,I,0]); r=ell*sp.Matrix([1,1,-1,-I,0])
eps=sp.Matrix([1,0,1,0,0]); zet=sp.Matrix([1,0,-1,0,0])
K=sp.Matrix([-ell,-ell,I*m,0,m]); L=sp.Matrix([-ell,-ell,-I*m,0,-m])
for v in (p,r,K,L):
    assert dot(v,v)==0
assert p+r+K+L==sp.zeros(5,1)
assert dot(p,eps)==dot(r,zet)==dot(p+r,p+r)==0
F=p*eps.T-eps*p.T; G=r*zet.T-zet*r.T
T=F*eta5*G.T+G*eta5*F.T-eta5*sp.trace(F.T*eta5*G*eta5)/2
U=K*L.T+L*K.T-eta5*dot(K,L)
assert ((p+r).T*eta5*T).applyfunc(sp.simplify)==sp.zeros(1,5)
assert ((p+r).T*eta5*U).applyfunc(sp.simplify)==sp.zeros(1,5)
assert sp.simplify(sp.trace(eta5*U))==0 # 10D extension only adds zero at pole
assert sp.simplify(sp.trace(U.T*eta5*T*eta5))==-8*m**2*ell**2
print("Nonzero exact closed-channel stress-tensor residue -8 m^2 ell^2.")

# Direct open exchange plus contact vs field redefinition of leading DBI
s0,t0,u0,a=sp.symbols('s0 t0 u0 a')
# s0=(p+r)^2 etc; cubic diagram with t0 propagator gives a^2*t0/4
remainder=a*a*s0/2+a*a*t0/4+a*a*u0/4
assert sp.simplify(remainder.subs(u0,-s0-t0)-a*a*s0/4)==0
assert sp.simplify(remainder.subs({s0:-4*m*m,t0:2*m*m,u0:2*m*m,a:-sp.Rational(3,4)}))==-sp.Rational(9,16)*m*m
print("DBI Einstein-dilaton contact+exchange remainder -9m^2/16 at threshold.")

# Stieberger special transverse-polarization structure K1=tu, K2=0.
eta10=sp.diag(-1,*([1]*9))
def emb(v):
    return v.col_join(sp.zeros(5,1))
E=sp.zeros(10); E[5,6]=E[6,5]=1/sp.sqrt(2)
Z=sp.zeros(10,1);Z[3]=1
P=emb(sp.Matrix([m,m,0,0,0])); R=emb(sp.Matrix([m,-m,0,0,0]))
K=emb(sp.Matrix([-m,0,0,0,m])); L=emb(sp.Matrix([-m,0,0,0,-m]))
assert P+R+K+L==sp.zeros(10,1)
for v in (P,R,K,L):
    assert dot(v,v,eta10)==0 and (E*eta10*v)==sp.zeros(10,1)
    assert dot(v,Z,eta10)==0
assert E*eta10*Z==sp.zeros(10,1)
assert sp.trace(E*eta10)==0
assert sp.trace(E*eta10*E*eta10)==1
assert dot(Z,Z,eta10)==1
alpha,s,t,u,z2,z3=sp.symbols('alpha s t u z2 z3')
K1=t*u; K2=0
F1=-1/s-z2*s/4+z3*(3*s*s+2*t*u)/16
A=sp.expand(K1*F1)
assert sp.simplify(A.subs({t:-s/2,u:-s/2})-(-s/4-z2*s**3/16+7*z3*s**4/128))==0
assert [dot(P,R,eta10),dot(P,K,eta10),dot(P,L,eta10)]==[-2*m*m,m*m,m*m]
print("Stieberger Eqs (5.26),(5.37) reduce to tu*F1; threshold series checked.")

# Fixed wound mass elastic Compton kinematics, all outgoing.
w,d=sp.symbols('w d',positive=True)
wp=m*w/(m+d*w)
s_sub=alpha*d*w*wp
t_sub=-alpha*m*w
u_sub=alpha*m*wp
assert sp.simplify(s_sub+t_sub+u_sub)==0
reg=A+t*u/s
reg_soft=sp.series(reg.subs({s:s_sub,t:t_sub,u:u_sub}),w,0,5).removeO().expand()
expected=(z2*alpha**3*d*m*m/4+z3*alpha**4*m**4/8)*w**4
assert sp.simplify(reg_soft-expected)==0
# Full leading pole at fixed d is independent of omega: -tu/s=alpha*m^2/d.
assert sp.simplify((-t*u/s).subs({s:s_sub,t:t_sub,u:u_sub}))==alpha*m*m/d
print("Elastic fixed-m hard regular coefficient omega^4: alpha^3 d m^2 zeta(2)/4 + alpha^4 m^4 zeta(3)/8.")
