import sympy as s
A,B,C,P=s.symbols('A B C P', nonzero=True)
S=lambda a,b:(b+a)/(2*(b-a))
J=lambda a,b:a*b/(b-a)**2
W=lambda a,b,c:S(a,b)-S(a,c)+S(b,c)
F=(C-B)*(P-A)/((B-A)*(C-P))
Omega=-W(A,B,C)*F
dOmega=-A*s.diff(Omega,A)-B*s.diff(Omega,B)
dF=P*s.diff(F,P)
G=W(A,B,P)*J(C,P)*(P-A)*(P-B)/(P*(B-A))
for signs in [(1,1),(1,-1),(-1,1),(-1,-1)]:
    x,y=signs
    d=s.expand(s.together(J(A,C)+dOmega-x*G-y*W(A,B,C)*dF).as_numer_denom()[0])
    assert (d==0)==(signs==(1,-1))
print('Exact local rational PCO identity: unique sign (+,-)')
u,X,e,L,M,a=s.symbols('u X e L M a', positive=True)
c=2*a+u*u
g=u*X**2+u*u*X+3
integ=lambda f,var,lo,hi: s.Poly(s.expand(f),var).integrate().as_expr().subs(var,hi)-s.Poly(s.expand(f),var).integrate().as_expr().subs(var,lo)
bulk=integ(integ(s.diff(g,u),X,c,M),u,e,L)
wall=-integ(g.subs(X,c)*s.diff(c,u),u,e,L)
edge=integ(g.subs(u,L),X,c.subs(u,L),M)-integ(g.subs(u,e),X,c.subs(u,e),M)
assert s.expand(bulk+wall-edge)==0
# Finite-part signs verified on an explicit kernel with the same leading singularity.
Cfn=lambda u:2/u+1
ff=lambda u:2/u**2
prim=-4*a/u+2*u
assert s.expand(s.diff(prim,u)-c*ff(u))==0
fp=prim.subs(u,L)-prim.subs(u,e)-c.subs(u,0)*Cfn(e)
primitive=-2*M/u-prim
assert s.expand(s.diff(primitive,u)-ff(u)*(M-c))==0
ns=-2*(primitive.subs(u,L)-primitive.subs(u,e)-(M-c.subs(u,0))*Cfn(e))
assert s.expand(ns-2*M*Cfn(L)-2*fp)==0
print('Variable lower-wall Stokes and NS finite-part signs: PASS')
