"""Imaginary-source projection, finite contacts and ordered spectator ledger."""
import sympy as S
import mpmath as mp
from math import factorial
z, x, u = S.symbols('z x u')
y = S.symbols('y', positive=True)
A = 1-z
# Expand in the nilpotent variable first, keeping the angle exact.
D = 1/(A-2*x*u*y-x**2)
def mean4(obj):
    terms = S.Poly(obj.series(x,0,5).removeO().expand().coeff(x,4),u)
    return S.factor(sum(c*y**0/(l+1) for (l,),c in terms.terms() if not l%2).subs(y,S.sqrt(z)))
rows=[mean4(expr) for expr in (D,-2*z*D**2,-2*y*x*u*D**2,-2*x**2*D**2)]
q, p1, p2, p3 = params = S.symbols('q P1 P2 P3')
def integral(f):
    # w=p^2/(1+p^2), p=s/h. Use a compact rational integral.
    w=S.Symbol('w')
    return S.integrate(S.cancel(30*f.subs(z,-w/(1-w))/(1-w)**2),(w,0,1))
proj=list(map(integral,rows))
assert proj==[3,-2,8,-20], proj
shape=sum(a*b for a,b in zip(rows,params))
slopes=[S.expand(shape.series(z,0,3).coeff(z,n)/rows[0].series(z,0,3).coeff(z,n)) for n in range(3)]
assert S.expand(3*(5*slopes[0]-7*slopes[1]+3*slopes[2])-S.Matrix(proj).dot(S.Matrix(params)))==0
# A shape invisible at all three Taylor orders but not on the common cut.
extra=z**3/(1-z)**6
assert integral(extra)==-S.Rational(3,2)
print('Scaled source ->',proj,'; order-six control ->',integral(extra))
mp.mp.dps=36
for f,ref in zip(rows+[extra],proj+[-1.5]):
    F=S.lambdify(z,f,'mpmath')
    # Integrate on the original h axis at s=1, no Taylor expansion in s/h.
    assert abs(mp.quad(lambda h:60*h**(-3)*F(-1/h**2),[0,1,mp.inf])-ref)<mp.mpf('1e-28')
# Independent angular integration of the derivative of a 3d Gaussian at a=1.
# Leading delta prefactor pi^5/8, correction prefactor pi^3/16.
s = S.symbols('s', positive=True)
for n in range(6):
    H=S.hermite(2*n,s*u/2)*(-1)**n / 4**n
    polynomial=S.integrate(H,(u,-1,1))/2
    ratio= S.simplify((2/S.pi)*S.integrate(polynomial*S.exp(-s**2/4),(s,0,S.oo))/H.subs(s,0))
    assert S.simplify(ratio-S.gamma(n+1)/S.gamma(n+S.Rational(3,2)))==0
print('Gaussian moments n=0..5 pass; no corrected-vacuum division')
# Restoration of the quartic either before or after changing the linear source.
a,b,c,d,e,f=S.symbols('A B C D E F')
n=S.Symbol('n')
def moment(a,b,c,d,e,f):
    return a+(n+2)*b+2*n*c+(2*n*d+2*n*(2*n+1)*e+f)/(n+1)
delta = S.cancel(moment(a-2*d-6*e,b-2*c+4*e,c-4*e,d,e,f)-moment(a,b,c,d,e,f))
assert S.simplify(delta - (-2*d-4*c+2*e+(-2*c-4*e)*n))==0
print('Source restoration difference:',delta)
# Keep the 21 increments independent. Reconstruct each by adjacent differences.
p,L,B,C,U=S.symbols('p L b c U')
errors=S.symbols('u0:3')
eps=[]; ds=[]
for r in range(3):
    terms=S.symbols(f'd{r}_0:{6+r}'); ds.append(terms)
    e8=8*B+errors[r]
    hard=e8-(6+r)*C-sum(terms)
    assert hard+sum(C+term for term in terms)==e8
    eps.append(hard)
h=[U+p*r+L/S.Integer(1+r)+eps[r] for r in range(3)]
ans=S.expand(h[2].subs(S.solve(h[:2],[L,U])))
assert S.expand(3*ans-2*p-3*eps[2]+4*eps[1]-eps[0])==0
for j,wt in enumerate([-1,4,-3]):
    assert all(3*ans.coeff(v)==wt for v in ds[j])
assert ans.coeff(C)==-S.Rational(2,3) and ans.coeff(B)==0
print('21 independent increments pass; 3 times each row weight = -1, 4, -3')
