#!/usr/bin/env python3
"""Exact derivation of the collar maps from SWY B.1 (f1,f2,f3), plumbing w w'=-q and BPZ I(w)=-1/w."""
import sympy as S
I=S.I
def ok(c,m):
    assert c,m
    print('PASS',m)
a,rho,q=S.symbols('alpha rho q',positive=True); w,z=S.symbols('w z')
f1=2*w/(2*a+w); f2=(2*a+w)/(2*a-w); f3=(w-2*a)/(2*w)
M=lambda Z:1/(1-Z)                                   # 0->1->oo->0
ok(all(S.simplify(M(p)-r)==0 for p,r in((f1,f2),(f2,f3),(f3,f1))),'SWY B.1 maps are cyclic under z->1/(1-z): using slot 2 as the output is no loss')
f2inv=2*a*(z-1)/(z+1); ok(S.simplify(f2.subs(w,f2inv)-z)==0,'f2 inverse')
ket=lambda Z:S.simplify(-1/f2inv.subs(z,Z))          # outgoing ket coordinate = I(w_2)
t=1/(2*a)
gp,gm=ket(f1),ket(f3)
ok(S.simplify(gp-(t+w/(a**2*(1-t*w))))==0 and S.simplify(gm-(-t+w/(a**2*(1+t*w))))==0,'g_+-(w)=+-t+w/[alpha^2(1-+t w)], t=1/(2alpha)')
ok(S.simplify(gm+gp.subs(w,-w))==0,'g_-(w)=-g_+(-w)')
ok(S.limit(-1/f2inv,z,S.oo)==-t and S.simplify(ket(S.Integer(0))-t)==0,'node at slot 1: u=+t, W at slot 3: x_e=-t; node at slot 3: u=-t, W at slot 1: x_e=+t')
# the output puncture w_2=0 is at ket infinity, so the modulus is arg(z-x_e)
ok(S.limit(-1/w,w,0,'+')==-S.oo,'output puncture at ket infinity: arg(zeta), zeta=z-x_e, is the only modulus; the x jump at fixed zeta is pure fibre')
# pure node: closed string at z=+-i, open germ z=rho w', plumbing w w'=-q
wp=I/rho; pos=S.simplify(-q/wp)
ok(S.simplify(pos-I*rho*q)==0 and S.simplify(-q/(-I/rho)+I*rho*q)==0,"w w'=-q sends the pure-disk points +-i to w=+-i rho q: z(q)=g(i rho q), y(q)=g(-i rho q), same orientation")
ok(S.simplify(pos-q*(-1/wp))==0,"equivalently w=q*I(w'): the sewn ket is q^{L0} of the BPZ ket of the pure disk")
qq=S.symbols('tau',real=True)
for s,g in((1,gp),(-1,gm)):
    ze=S.simplify(g.subs(w,I*rho*q)-(-s*t))
    D=a**2*(1+t**2*rho**2*q**2)
    ok(S.simplify(ze-(s*2*t+rho*q*(I-s*t*rho*q)/D))==0,f'side {s:+d}: zeta(q)={s:+d}*2t+rho q(i{-s:+d}*t rho q)/[alpha^2(1+t^2rho^2q^2)]')
    X=s*2*t-s*rho**2*q**2*t/D; Y=rho*q/D
    dth=S.simplify((S.diff(Y,q)*X-Y*S.diff(X,q))*D**2/(rho*a**2)*s)
    # = 2t(1-t^2rho^2q^2)+ t rho^2 q^2/alpha^2  up to positive factors
    ok(S.simplify(dth-(2*t*(1-t**2*rho**2*q**2)+t*rho**2*q**2/a**2))==0,'   s*d arg(zeta)/dq numerator = 2t(1-t^2 rho^2 q^2)+t rho^2 q^2/alpha^2 > 0 for t rho<1: modulus is monotone')
ok(S.simplify((gp.subs(w,I*rho*q)-gp.subs(w,-I*rho*q)).subs(q,0))==0,'q=0: Lambda reaches the edge at zeta=+-2t')
# seam data: |w(W)|=2alpha>1, closed points at |w|=rho q<sqrt q
ok(S.solve(S.Eq(f1.as_numer_denom()[1],0),w)==[-2*a],'W sits at |w|=2alpha>1 and the closed pair at |w|=rho q < sqrt q: seam annulus is empty for every 0<rho<1, alpha>1/2')
# disjoint unit half-disks of B.1: distance between |w1|=1 and |w2|=1 images; the images are half-disks centred on the real axis
l1,r1=f1.subs(w,-1),f1.subs(w,1); l2=f2.subs(w,-1)
ok(S.factor(l2-r1)==S.factor((2*a-3)/(2*a+1)),'B.1 unit half-disks are disjoint exactly for alpha>3/2 (alpha=3 allowed)')
fx=lambda e:e.subs({a:3,rho:S.Rational(1,6)})
for s,g in((1,gp),(-1,gm)):
    e=abs(complex(fx(g.subs(w,I*rho)+s*t)))
    print('   alpha=3 rho=1/6 side',s,' zeta(1)=',complex(fx(g.subs(w,I*rho)+s*t)),' |zeta(1)|=',e); assert 0<e<.334
    assert abs(complex(fx(g.subs(w,I*rho))))<1
ok(True,'alpha=3, rho=1/6: |zeta(1)|<.334<R=.4, R+t=.5667<1, all positions inside the output unit disk')
print('ALL PASS')
