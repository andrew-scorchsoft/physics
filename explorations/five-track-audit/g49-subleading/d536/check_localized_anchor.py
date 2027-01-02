"""D508 exact Euclidean kernel sign, actual sampling and strict localized-map algebra.
No physical BV-Haar identification. Corrected D534 sign is used only after the anchor.
"""
import sympy as S
import mpmath as mp
# 1: strict pure Dinst bracket, output and spectator phase lock (before measured values).
a,b,c,d,w,v=S.symbols('a b c d w v')
X=S.Matrix([[0,1],[0,0]]);Y=X.T;M=S.diag(w*v,0);C=X*Y-Y*X
E0=S.diag(1,0);Es=S.diag(0,1);u=w*v
assert C==E0-Es
assert S.trace((X*M-M*X)*Y)==-u
assert S.trace((Y*M-M*Y)*X)==u
assert S.trace(M*C)==S.trace(M*E0)==u
assert S.trace(M*Es)==0
# two field-variation pieces give 2 L3 bracket, inverse map removes one.
ell=S.symbols('ell');raw=2*ell*S.trace(M*C)-ell*S.trace(M*C)
assert raw==ell*u
# Frozen-background separate probe sees no DD correction. Full W-field derivative does.
Vspec=S.Matrix([0,1]);assert (a*M*E0+b*E0*M)*Vspec==S.zeros(2,1)
e,hh,tau=S.symbols('e hh tau');w0,w1,b0,b1,v0,v1,q0,q1=S.symbols('w0 w1 b0 b1 v0 v1 q0 q1')
U=S.Matrix([[w0,w1],[tau*v0,tau*v1]]); VV=S.Matrix([[b0,tau*q0],[b1,tau*q1]]); MM=U*VV
rho=w0*b0+w1*b1; Z=S.Matrix([[v0,v1]]); W0=S.Matrix([[w0,w1]]); Wbar=S.Matrix([b0,b1]);Hvec=(Z*Wbar)[0]*W0
DA=(a*MM*E0+b*E0*MM)*U-c*S.trace(VV*E0*U)*U
DB=e*MM*U-hh*S.trace(MM)*U
row=lambda mat:S.simplify(mat[1,:].diff(tau).subs(tau,0))
assert row(DA)==S.simplify(a*Hvec-c*rho*Z)
assert row(DB)==S.simplify(e*Hvec-hh*rho*Z)
# The normalization to the negative leading D3 cube gives aligned/orth rates (c-a,c),(h-e,h).
# One-dimensional reduced EOM Hessian (1,2) cancels in 2 r_align-r_orth.
cloc,q=S.symbols('cloc q');assert S.expand(2*(cloc+q)-(cloc+2*q))==cloc
assert S.expand(2*(cloc-a+q)-(cloc+2*q))==cloc-2*a
assert S.expand(2*(hh-e+q)-(hh+2*q))==hh-2*e
Ps,P3s=S.symbols('Ps P3s')
# Only after full derivative is fixed, insert D534 corrected raw polarizations.
a0=-4*Ps;e0=4*P3s
assert S.solve(S.Eq(c-2*a0,8*Ps),c)==[0]
assert S.solve(S.Eq(hh-2*e0,-8*P3s),hh)==[0]
assert (cloc-2*a0-8*Ps).expand()==cloc
assert S.expand(2*a0-0)==-8*Ps
# Ghost-frame relabeling: c3' = c3 + epsilon R V c W, s(V c W)=-r Vc^2W.
# Relative normalization to -r D3 cube gives c' = c - K(R), and g' = g - R.
g,K,R,cc=S.symbols('g K R cc')
assert S.expand((cc-K*R)-K*(g-R))==cc-K*g
assert S.expand((cc-K*R-2*a)-(K*(g-R)-2*a))==cc-K*g
# 2: D508 source kernel positivity, from its EXACT rational orbit densities.
x,z,t=S.symbols('x z t')
N3c=9*x**6-27*x**5+9*x**4+27*x**3+3*x**2-21*x-22
D3c=72*x**2*(x-2)*(x-1)**2*(x+1)
N3t=1121931*z**10+236196*z**9-204849*z**8+224532*z**7+953946*z**6+183996*z**5+26298*z**4-11844*z**3-2933*z**2-48*z+7
D3t=4*(z-1)*(z+1)**3*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2
Pc=S.Poly(S.cancel((1+t)**6*(-N3c).subs(x,t/(1+t))),t)
Pt=S.Poly(S.cancel((1+t)**10*N3t.subs(z,t/(36*(1+t)))),t)
assert all(a>0 for a in Pc.all_coeffs()) and all(a>0 for a in Pt.all_coeffs())
print('exact positive transformed numerators',Pc.all_coeffs(),Pt.all_coeffs())
# D3c denominator negative for 0<x<1; D3t denominator positive for 0<=z<=1/36.
alpha=S.Integer(3);z0=1/(4*alpha**2);x0=4*z0/(1+z0)**2;RR=(1+z0)/(alpha*(1-z0));L0=1/(4*alpha)
assert 0<x0<1-x0<1 and 0<z0< S.Rational(1,9)
assert 0<L0<RR/4<1
# All L(h) positive real Gaussian multipliers. D508 torus measure conversion:
# C_D/C3=(2π√α′)^4, momentum sum per V=(2π)^−4∫d⁴p,
# dimensionless v=√α′p -> cancel exactly.
alp=S.symbols('alpha_prime',positive=True)
assert S.simplify((2*S.pi*S.sqrt(alp))**4/(2*S.pi)**4/alp**2)==1
# Integral of e^(-a|v|²) over R^4=π²/a².
A=S.symbols('A',positive=True);rr=S.symbols('r',nonnegative=True)
assert S.simplify(2*S.pi**2*S.integrate(rr**3*S.exp(-A*rr**2),(rr,0,S.oo)) == S.pi**2/A**2)==True
mp.mp.dps=55
f=S.lambdify(x,N3c/D3c,'mpmath');gfn=S.lambdify(z,N3t/D3t,'mpmath')
Lm=mp.mpf(str(L0.evalf(60)));Rm=mp.mpf(str((RR/4).evalf(60)));zm=mp.mpf(1)/36;xm=4*zm/(1+zm)**2
local=mp.pi**2*mp.quad(f,[xm,.5,1-xm])/mp.log(Lm*Rm)**2
local+=mp.pi**2*mp.quad(lambda zz:gfn(zz)/mp.log(Lm*(1+zz)/(12*(1-zz)))**2,[0,zm])
assert local>0
print('continuum localized ghost anchor at alpha3:',mp.nstr(local,45))
# 3: corrected input (D534), sign P(3)<0 certified from D469 exact antiderivative.
F=x/36+(16*x-5)/(72*x*x-72*x)-7*S.log(x)/36+7*S.log(2-x)/216+5*S.log(1-x)/18-S.log(x+1)/216
G=-3*z-(-213647*z**3+143037*z**2+11087*z-2077)/(81000*z**4-162000*z**3+80000*z**2+2000*z-1000)-S.Rational(231943,40000)*S.log(1-z)+S.Rational(19,24)*S.log(S.Rational(1,3)-z)+S.Rational(207,1600)*S.log(S.Rational(1,9)-z)-S.Rational(2483,10000)*S.log(z+S.Rational(1,9))-S.Rational(5,12)*S.log(z+S.Rational(1,3))+S.Rational(517,400)*S.log(z+1)
P=S.expand((F.subs(x,1-x0)-F.subs(x,x0)+G.subs(z,z0)-G.subs(z,0))/4)
# Rigorous exact rational bound for each rational log, from atanh series.
def series_log_interval(r,n=28):
 assert r.is_Rational and r>0
 t=(r-1)/(r+1)
 middle=2*sum(t**(2*j+1)/S.Integer(2*j+1) for j in range(n))
 err=2*abs(t)**(2*n+1)/(S.Integer(2*n+1)*(1-t*t))
 return middle-err,middle+err
def log_interval(r):
 assert r.is_Rational and r>0
 k=0
 while r>2:r/=2;k+=1
 while r<1:r*=2;k-=1
 a,b=series_log_interval(r); c,d=series_log_interval(S.Integer(2))
 return a+min(k*c,k*d),b+max(k*c,k*d)
# log terms linear; SymPy may have evaluated log(rational) into rational log differences.
logs=P.atoms(S.log);const=P.xreplace({l:0 for l in logs});assert const.is_Rational
lo=hi=const
for l in logs:
 coeff=P.coeff(l);assert coeff.is_Rational
 l0,l1=log_interval(l.args[0]);lo+=min(coeff*l0,coeff*l1);hi+=max(coeff*l0,coeff*l1)
assert hi<0 and hi-lo<S.Rational(1,100000)
print('certified D469 P(3) interval',lo.evalf(21),hi.evalf(21))
# D534: actual neutral EOM invariant c=2r_al-r_orth=8P <0 (not old sign).
assert 8*hi<0
print('PASS strict localized anchor positive for every finite torus vs full-map neutral requirement c=0 (frozen-probe requirement 8P<0); co-transported ghost reframe cannot alter defect')
