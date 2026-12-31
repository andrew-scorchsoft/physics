"""D353. Shifts, saturated slopes, disk-coefficient form of I_J, and auxiliary-triplet legs. SymPy."""
import sympy as s
q,P1,P2,P3,n=s.symbols('q P1 P2 P3 n'); z,l,g,sg,e=s.symbols('z ell s sigma epsilon')
h,J,Z,R=s.symbols('h J Z R',positive=True)
IJ=P1-P2+P3; Iq=q+2*P2-6*P3; Lw=3*q-2*P1+8*P2-20*P3
assert s.expand(Lw-3*Iq+2*IJ)==0
# shifts read off directly from w=(J+v)^2/h^2 by substituting each map; -2N/h = delta w
w=J**2/h**2+2*J*Z/h**3+R/h**4
def shift(sub):
    d=s.expand(s.diff(w.subs(sub,simultaneous=True),e).subs(e,0))
    return [s.simplify(-d.coeff(J,2)*h/2), s.simplify(-d.coeff(J,1)*h**2/(2*Z)), s.simplify(-d.coeff(J,0)*h**3/(2*R))]
maps={'chi(1+zh)':({h:h*(1+2*e*z*h),Z:Z*(1+e*z*h),R:R*(1+2*e*z*h)},8*z),
      'lambda(1+lh)':({Z:Z*(1+2*e*l*h),R:R*(1+4*e*l*h)},-8*l),
      'J(1+sh)':({J:J*(1+e*g*h)},0)}
tab={k:shift(v[0])+[v[1]] for k,v in maps.items()}
# J -> J+sigma chi.L^c = J+sigma h v :  delta w = 2 sigma (J.v+v^2)/h, J.v=JZ/h, v^2=R/h^2
tab['J+sigma chi.L']=[0,-sg,-sg,0]
for k,(a,b,c,dq) in tab.items():
    t={P1:a,P2:b,P3:c,q:dq}
    print(f"{k:16s} dP={a,b,c} dq={dq}  dI_J={s.expand(IJ.subs(t))} dI_q={s.expand(Iq.subs(t))} dL={s.expand(Lw.subs(t))}")
    assert s.expand(IJ.subs(t))==0
assert tab['chi(1+zh)'][:3]==[2*z,5*z,3*z] and tab['lambda(1+lh)'][:3]==[0,-2*l,-2*l] and tab['J(1+sh)'][:3]==[-g,-g,0]
# saturated slopes (D315): derive both ratios from the x^4 projection, then use them
S=lambda k:q-2*(k*(2*k+1)*P1+4*k*P2+10*P3)/(2*k+5)
x,u,y=s.symbols('x u y')
D0=1/(1-y**2-2*x*u*y-x**2)
def top(f): return s.series(s.integrate(s.expand(s.series(f,x,0,5).removeO().coeff(x,4)),(u,-1,1))/2,y,0,9).removeO()
lead=top(D0); t1,t2,t3=[top(D0**2*a) for a in (y**2,x*u*y,x**2)]
for k in range(4):
    r=[s.nsimplify(s.expand(T).coeff(y,2*k)/s.expand(lead).coeff(y,2*k)) for T in (t1,t2,t3)]
    assert s.simplify(q-2*(P1*r[0]+P2*r[1]+P3*r[2])-S(k))==0
print('S0-2S1+S2 =',s.factor(S(0)-2*S(1)+S(2)))
assert s.expand(S(0)-2*S(1)+S(2)+s.Rational(32,63)*IJ)==0
r={P2:P1+P3}
print('with I_J=0: S_n =',s.factor(s.simplify(S(n).subs(r))),'; I_q-(S0+2P1)=',s.expand((Iq-S(0)-2*P1).subs(r)),'; I_q-(2S0-S1)=',s.simplify((Iq-2*S(0)+S(1)).subs(r)))
assert s.expand((Iq-S(0)-2*P1).subs(r))==0
# D315 POLES section 3 coefficients
a,b,c,d,ee,f,gg,k,L=s.symbols('a b c d e f g k L')
I=s.expand((a+b)-(a-ee-gg-d-f+c)+(k-d-f+c)); print('I_J in block coefficients:',I); assert I==b+ee+gg+k
stub=dict(zip((a,b,c,d,ee,f,gg,k),[L*t for t in (1,-1,-1,-1,1,-1,1,-1)])); assert I.subs(stub)==0
F=s.symbols('F_pp F_pl F_lp F_ll'); print('in finite plumbing constants:',I.subs({b:-F[0],ee:F[1],gg:F[2],k:-F[3]}))
# auxiliary triplet D: weight exp(-D^2/4+ i D.W) -> mean 2iW, covariance 2. zz=J.W, r=|W|; v -> const W/r^2 after saturation
rr,zz=s.symbols('r z',positive=True); al,be,ga,de=s.symbols('F_DD F_DJ F_Dv F_hD')
ins=al*rr*(6-4*rr**2)+be*rr*2*s.I*zz+ga*rr*(2*s.I*rr**2)/rr**2+de*(3/rr)*2*s.I*rr**2
A,B,C=s.symbols('A B C')
sol=s.solve(s.Poly(s.expand(ins-(A*rr+B*rr**3+C*rr*zz)),rr,zz).coeffs(),[A,B,C],dict=True)
print('auxiliary legs only fill the affine profiles A,B,C:',sol[0])
yn=A+(n+2)*B+2*n*C; assert s.expand(yn.subs(n,2)-2*yn.subs(n,1)+yn.subs(n,0))==0
