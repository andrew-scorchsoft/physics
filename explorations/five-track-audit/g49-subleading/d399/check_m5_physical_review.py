import sympy as s
u,c,d,V,A,V0,V1,b,tau=s.symbols('u c d V A V0 V1 b tau', positive=True)
D=u*c+u*d+c*d
weights=[u*(c+d)/D,c*(u+d)/D,d*(u+c)/D]
assert s.cancel(sum(weights)-2)==0
# suppress charge divisor and common exponential; recover exact radial band
f=-8*(4*s.pi)**-4/(V**2*(4*s.pi*V/A))
B=s.integrate(f,(V,V0,V1)); expected=-(4*s.pi)**-4*A/s.pi*(V0**-2-V1**-2)
assert s.simplify(B-expected)==0
shift=B.subs(V0,V0*(1+b*tau))
assert s.simplify(s.diff(shift/B,tau).subs(tau,0)+2*b*V0**-2/(V0**-2-V1**-2))==0
print('actual D362 weight average 2/3, fixed determinant band and cutoff half-power: pass')
# Work directly with X,Y hyperbolic Laplacian for nontrivial polynomial and check finite Casimir
X,Y=s.symbols('X Y', real=True); H0=(1+X**2+Y**2)/(2*Y); H1=(1-X**2-Y**2)/(2*Y); H2=X/Y
def Lap(w):return s.cancel(Y**2*(s.diff(w,X,2)+s.diff(w,Y,2)))
w=H0**2*H1**2*H2+3*H0*H2**2+2*H1-1
# use direct X,Y derivatives, not ambient polynomial formula
for j in range(6):w=s.cancel(Lap(w)-j*(j+1)*w)
assert w==0
out=lambda p:s.cancel((-Y*s.diff(p,X)).subs(X,0))
w=H2**3
assert out(w)==0 and out(Lap(w))==-6
print('finite Casimir annihilation (degree 5) and higher normal-derivative nonzero control: pass')
