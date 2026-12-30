# symbolic checks of the closed forms used in the proofs
import sympy as sp
r,nu,lam=sp.symbols('r nu lam',positive=True)
S,C=sp.sinh(r),sp.cosh(r)
reg=(sp.sin(nu*r)*C-nu*sp.cos(nu*r)*S)/S**3
irr=(sp.cos(nu*r)*C+nu*sp.sin(nu*r)*S)/S**3
for f in (reg,irr):
    e=sp.diff(f,r,2)+4*C/S*sp.diff(f,r)+(4+nu**2)*f
    print('M2=0 radial ODE residual:',sp.simplify(sp.expand(sp.simplify(e*S**5).rewrite(sp.exp))))
# R=g/sinh^2 -> Poeschl-Teller
g=sp.Function('g')(r); M2=-lam*(lam+3)
R=g/S**2
e=(sp.diff(R,r,2)+4*C/S*sp.diff(R,r)+(M2/S**2+4+nu**2)*R)*S**2
t=sp.diff(g,r,2)-((lam+1)*(lam+2)/S**2-nu**2)*g
print('Poeschl-Teller residual:',sp.simplify((e-t).rewrite(sp.exp)))
th=nu*r-sp.atan(nu*sp.tanh(r))
print("theta' - nu(1-sech^2/(1+nu^2 tanh^2)) =",sp.simplify((sp.diff(th,r)-nu*(1-sp.sech(r)**2/(1+nu**2*sp.tanh(r)**2))).rewrite(sp.exp)))
print('regular mode at r->0:',sp.limit(reg,r,0), ' (nu(1+nu^2)/3)')
