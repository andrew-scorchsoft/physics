import sympy as S
m = S.symbols("m", nonnegative=True, integer=True)
c = S.symbols("c", positive=True)
A,B,C,D = S.symbols("A B C D", real=True)
mat = S.Matrix([[8,0,12+2*m,0],[0,6,0,14+2*m],[-2,0,-2,0],[0,-2,-4*c,-2],[0,0,0,-4*c]])
assert S.expand(mat[[0,2],[0,2]].det()) == 4*(m+2)
assert S.simplify(mat[[0,2,1,4],:].det() - 96*c*(m+2)) == 0
I = S.Matrix([[6*c/(m+2),1,24*c/(m+2),3,(m+4)/(2*c)]])
assert (I*mat).applyfunc(S.simplify) == S.zeros(1,4)
dh,du,s1,s2,s3=S.symbols("dh du s1 s2 s3")
dd=-s3/(4*c); cc=(dh+4*s1)/(2*(m+2)); aa=-s1/2-cc; bb=-s2/2-dd-2*c*cc
target=S.Matrix([dh,du,s1,s2,s3])
delta=(mat*S.Matrix([aa,bb,cc,dd])-target).applyfunc(S.simplify)
assert delta[[0,2,3,4],:] == S.zeros(4,1)
assert S.simplify(delta[1]+(I*target)[0]) == 0
# Derive the pure scalar divergence directly in all ten Cartesian coordinates.
rr=S.symbols("r:6", real=True); ww=S.symbols("w:4", real=True)
h=sum(x*x for x in rr); u=sum(x*x for x in ww)
v=[x*(A*h+B*u) for x in rr]+[x*(C*h+D*u) for x in ww]
div=sum(S.diff(vv,x) for vv,x in zip(v,rr+ww))
drho=div+(4+m)*sum(vv*S.diff(u,x) for vv,x in zip(v,rr+ww))/u-sum(vv*S.diff(h*u+c*u*u,x) for vv,x in zip(v,rr+ww))
assert S.cancel(drho-(S.Matrix([[h,u,h*h*u,h*u*u,u**3]])*mat*S.Matrix([A,B,C,D]))[0]) == 0
# Ordinary moments with Gamma recurrence, including r conditional moments.
for mm in range(13):
    G=lambda j:c**(-S.Rational(j,2))*S.gamma(S.Rational(mm+3+j,2))/S.gamma(S.Rational(mm+3,2))
    moments=S.Matrix([[3*G(-1),G(1),12*G(-1),3*G(1),G(3)]])
    assert (moments/G(1)-I.subs(m,mm)).applyfunc(S.simplify)==S.zeros(1,5)
assert S.simplify((c**(-S.Rational(1,2))*S.gamma(4)/S.gamma(S.Rational(7,2))).subs(c,1/(16*S.pi**3)))==64*S.pi/5
K,beta=S.symbols("K beta")
assert S.simplify((I.subs(m,4)*S.Matrix([0,beta,0,4*c*K,0]))[0]-beta-12*c*K)==0
print("all-m exact divergence/rank/inverse, 13 Gamma-moment rows, D470/D468 diagnostic passed")
