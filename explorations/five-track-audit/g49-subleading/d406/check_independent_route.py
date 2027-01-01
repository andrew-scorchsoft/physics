"""Local source algebra and finite BV countermodel. No worldsheet integration."""
import sympy as s

a, I, P, Q, kappa, y, N = s.symbols("a I P Q kappa y N", real=True)
AA = 4*a*I
DD_before = -4*a*(I+1-P-Q)
DD = DD_before+4*a
DA = -4*s.I*a*(I-P)
AD = -4*s.I*a*(I-Q)
pair_pp = (AA-DD+s.I*(DA+AD))/2
pair_pm = (AA+DD+s.I*(DA-AD))/2
assert s.simplify(pair_pp-2*a*(4*I-2*P-2*Q)) == 0
assert s.simplify(pair_pm-4*a*Q) == 0
assert s.simplify((AA+DD_before+s.I*(DA-AD))/2-pair_pm) == -2*a
assert s.simplify((AA+DD+s.I*(4*a*(I-P)-4*a*(I-Q)))/2-pair_pm) != 0
Dplus = 4*s.pi*s.I*kappa*y
gc = kappa/(2*s.pi)
subs = {a:s.pi*kappa**2*y}
anti = (2*a/Dplus).subs(subs) + s.I*gc*s.pi*(8-7)
plus = (2*a*(4*N-1)/Dplus).subs(subs) + s.I*gc*s.pi*15
assert s.simplify(anti) == 0
assert s.simplify(plus+2*s.I*kappa*(N-4)) == 0
assert s.simplify(pair_pm.subs(Q,0)) == 0
anti_alt=s.I*gc*s.pi*(8-8)
plus_alt=(8*a*N/Dplus).subs(subs)+s.I*gc*s.pi*16
assert anti_alt == 0
assert s.simplify(plus_alt+2*s.I*kappa*(N-4)) == 0

w, H0, H1, x = s.symbols('w H0 H1 x', real=True)
R = s.exp(2*s.pi*s.I*x-2*s.pi*y)*y**w*(H0+H1/y)
X = s.I*y*s.diff(R,x)+w*R
Y = y*s.diff(R,y)
assert s.simplify(-X+Y - (-H1/y)*s.exp(2*s.pi*s.I*x-2*s.pi*y)*y**w) == 0

j,b,d,Rcut = s.symbols("j b d Rcut", real=True)
rho0 = s.exp(-x**2/2)/s.sqrt(2*s.pi)
rhoj=s.exp(d*j)*(1+b*j)*s.exp(-(1+b*j)**2*x**2/2)/s.sqrt(2*s.pi)
drho=s.diff(rhoj,j).subs(j,0)
assert s.simplify(drho-d*rho0-b*s.diff(x*rho0,x)) == 0
assert s.integrate(drho,(x,-s.oo,s.oo)) == d
cut_transport=(b*x*rho0).subs(x,Rcut)-(b*x*rho0).subs(x,-Rcut)
assert s.simplify(cut_transport-2*b*Rcut*rho0.subs(x,Rcut)) == 0
print("local pair, soft derivative, and BV transport identities pass")
