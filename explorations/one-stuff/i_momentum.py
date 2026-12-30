"""D263 role I. What does a momentum law alone give, if the clock rate is not a separate field?  Run: python3 i_momentum.py"""
import sympy as sp
t,x,y,z=sp.symbols('t x y z'); X=(x,y,z); d=sp.diff
h=sp.Matrix(3,3,lambda i,j:sp.Function('h%d%d'%(min(i,j),max(i,j)))(t,*X)); tr=h.trace()
G00=(sum(d(h[i,j],X[i],X[j]) for i in range(3) for j in range(3))-sum(d(tr,q,2) for q in X))/2
G0=[d(sum(d(h[i,j],X[j]) for j in range(3))-d(tr,X[i]),t)/2 for i in range(3)]
print("1. d_t G00 - d_i G0i =",sp.simplify(d(G00,t)-sum(d(G0[i],X[i]) for i in range(3))),
      " so G0i=8piG T0i plus energy conservation gives d_t(G00-8piG rho)=0")
lam,k,pd,B,ps=sp.symbols('lambda k psidot B psi',real=True)
K=3*pd+k**2*B; kin=3*pd**2+2*pd*k**2*B+k**4*B**2-lam*K**2
Bs=sp.solve(sp.diff(kin,B),B)[0]; A=sp.factor(sp.simplify(kin.subs(B,Bs))/pd**2)
print("2. extra scalar wave, trace weight lambda: L =",A,"psidot^2 + 2 k^2 psi^2 ; omega^2/k^2 =",sp.factor(-2/A))
print("   sign of (kinetic, omega^2): ",{str(v):(sp.sign(A.subs(lam,v)),sp.sign((-2/A).subs(lam,v))) for v in (sp.Rational(1,5),sp.Rational(1,2),sp.Rational(11,10))})
ck=2.998e8/(10*3.086e19); t0=4.35e17
print("3. if the energy law is an attractor (Z4 damping kappa), leftover at 10 kpc fades at (ck)^2/(2 kappa): survives 13.8 Gyr only if kappa > %.1e /s or kappa < about %.1e /s"%(ck**2*t0/2,1/t0))
