import sympy as S
s,a,p,b,z,y,x,A=S.symbols('s a p b z y x A',nonzero=True)
v,d,k=S.symbols('v d k')
Cb=p*p/(a*a*(a-p));Cd=b*p*(b-p)/(a*(a-b)*(a-p));Cv=-b*b/(a*a*(a-b))
assert S.factor(b*Cb+Cd+p*Cv)==0
hp,hm=S.symbols("hplus hminus")
assert S.factor(hp*(-S.I*s*hm)+hm*(S.I*s*hp))==0 # pure source-local radius b0²
# Check full five-column Schiffer determinant finite chart, then μ→∞ coefficients.
r=S.symbols('r',nonzero=True)
C=-S.Matrix([[0,d,v,0,k],[1/a,1/a**2,1/(a-b),1/(a-r),1/(a-p)],[1,0,1,1,1],[0,1,b,r,p],[0,0,b*b,r*r,p*p]]).det()
assert S.factor(S.limit(C/r**2,r,S.oo)-(Cb*v+Cd*d+Cv*k))==0
M=S.Matrix([[0,d,v,0],[1,0,1,1],[0,1,b,r],[0,0,b*b,r*r]]).det()
assert S.factor(S.limit(M/r**2,r,S.oo)-(v-b*d))==0
print('Independent projective dilation and finite→infinity Schiffer determinant PASS',flush=True)
# Actual compact α=3,t=1/2, p=2-t. D461 full Möbius jets.
al=S.Integer(3);r0=1/(4*al**2);t0=4*r0/(1+r0)**2;R=(1+r0)/(al*(1-r0));delta=1/(al*(4*al**2-1));t=S.symbols('t');tstar=S.Rational(1,2)
g1=lambda w:t+R*t*(1-t)*w/(1+(R*(2*t-1)/2-delta*(1-2*t)/(1-2*t0))*w)
g2=lambda w:1+R*(1-t)*w/(1+(-R/2+delta*(1-2*t)/(1-2*t0))*w)
# Compute exact CFT partial derivative before substituting moving base row.
E=1/(y*y*(A-p)**2)-1/(p*p*(A-y)**2);P=(a-x)**2*(a-z)*(a-y)**4
G=lambda Cc:S.factor(-(S.diff(Cc*E*P,a)+2*S.diff(Cc*E*P,A)).subs(A,a)/4)
Gb,Gd,Gv=[G(q) for q in [Cb,Cd,Cv]]
B=4*((p-z)+(a-z))*(a-x)*(p-x)+(p-z)*(a-x)**2+(a-z)*(p-x)**2
M=(a-y)**2*(p-y)**2*B/(4*y*y*(a-p)**4)
Hs=[Gb+Gb.xreplace({a:p,p:a})-M,Gd+Gd.xreplace({a:p,p:a})+b*M,Gv,Gv.xreplace({a:p,p:a})]
# Finite ξ primitive differentiates to the smooth vertical component (at fixed p geometry).
Eint=1/(y*y*(A-p))+1/(p*(A-y)**2)
assert S.factor(S.diff(Eint,p)-E)==0
V=S.factor(-(S.diff(Cv*Eint*P,a)+2*S.diff(Cv*Eint*P,A)).subs(A,a)/4)
assert S.factor(S.diff(V,p)-Gv)==0
print('Finite explicit ξ endpoint derivative PASS',flush=True)
w=S.symbols('w')
for word in (1,2):
    gj=g1 if word==1 else g2;ga=g2 if word==1 else g1
    X=ga(0).subs(t,tstar);ax=S.diff(ga(w),w).subs({w:0,t:tstar});av=gj(0).subs(t,tstar);pv=S.Rational(3,2);da=S.diff(gj(0),t).subs(t,tstar);dp=-1;dD=2
    expr=0
    for eps in (1,-1):
        zval=S.factor(gj(eps*S.I*s).subs(t,tstar));yval=S.factor(gj(-eps*S.I*s).subs(t,tstar));D=(X-zval)*(X-yval)**2*(zval-yval)
        for bsign in (eps,-eps):
            bv=S.factor(gj(bsign*S.I*s).subs(t,tstar));db=S.factor(S.diff(gj(bsign*S.I*s),t).subs(t,tstar));wt=S.factor(S.diff(gj(w),w).subs({w:-bsign*S.I*s,t:tstar}));subs={a:av,p:pv,x:X,z:zval,y:yval,b:bv}
            H=sum(S.factor(q.subs(subs,simultaneous=True))*dfor for q,dfor in zip(Hs,(db,dD,dp,da)))
            expr-=S.factor(ax*S.I*s*wt*H/D)
    expr=S.factor(expr,extension=S.I)
    if word==1:target=1369*S.I*s*(84668971497*s**6+1447302090640*s**4-92183984739000*s**2-588655090800000)/(340515*(37*s-210*S.I)**3*(37*s+210*S.I)**3)
    else:target=5476*S.I*s*(84668971497*s**6-1354025097670*s**4-56044699718000*s**2+16351530300000)/(37835*(37*s-210*S.I)**3*(37*s+210*S.I)**3)
    assert S.factor(expr-target)==0
    print('Exact complete Möbius moving compact sample',word,S.series(expr,s,0,5),flush=True)
print('PASS exact all-PCO, smooth-fibre and nonaffine sample fixtures; numerical integrated result separately',flush=True)
