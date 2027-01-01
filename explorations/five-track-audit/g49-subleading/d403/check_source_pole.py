"""Implicit two-source pole and common-frame pair invariant; exact diagnostic."""
import sympy as s
a,x,y,Z,C,V,W,P,Q,U=s.symbols('a x y Z C V W P Q U')
k=Z*a+C*a*a/2+x*(V+P*a)+y*(W+Q*a)+x*y*U
r1,r2,r12=s.symbols('r1 r2 r12')
def coeff(z,i,j): return s.expand(z).coeff(x,i).coeff(y,j)
root=r1*x+r2*y+r12*x*y
test=s.expand(k.subs(a,root))
sol=s.solve([coeff(test,1,0),coeff(test,0,1),coeff(test,1,1)],(r1,r2,r12),dict=True)[0]
expected=-U/Z+(P*W+Q*V)/Z**2-C*V*W/Z**3
assert s.simplify(sol[r12]-expected)==0
# Multiply the full inverse by an arbitrary analytic scalar frame; its physical root
# and mixed derivative are unchanged, although the contact U varies.
b,d,e,f=s.symbols('b d e f')
kp=s.expand((1+b*a+d*x+e*y+f*x*y)*k)
get=lambda aa,ii,jj:s.expand(kp).coeff(a,aa).coeff(x,ii).coeff(y,jj)
expr=-get(0,1,1)/get(1,0,0)+(get(1,1,0)*get(0,0,1)+get(1,0,1)*get(0,1,0))/get(1,0,0)**2-2*get(2,0,0)*get(0,1,0)*get(0,0,1)/get(1,0,0)**3
assert s.simplify(expr-expected)==0
# Coordinate-independent nonzero second derivative although body/single marks match.
eta=s.symbols('eta')
assert s.simplify(expected.subs({Z:1,C:0,V:1,W:1,P:0,Q:0,U:eta})+eta)==0
# Laurent coefficient of mixed derivative of G=1/K in normalized linear unperturbed chart.
k0=k.subs({Z:1,C:0})
mixed=s.factor(s.diff(1/k0,x,y).subs({x:0,y:0}))
assert s.expand(mixed).coeff(a,-2)==2*P*W+2*Q*V-U or s.simplify(s.expand(mixed).coeff(a,-2)-(2*P*W+2*Q*V-U))==0
# Common scalar density correction is separately required to interpret a double pole.
print('first pole slopes:',sol[r1],sol[r2],'; mixed:',s.factor(expected))
print('Common analytic/invertible frame verified, independent second-source counterexample:',-eta)
print('Mixed G derivative Laurent coefficient a^-2:',s.expand(mixed).coeff(a,-2))
