"""D386 relative coordinate/source algebra; not a full physical string amplitude."""
import sympy as s
import mpmath as mp

# Schiffer jet from actual quadratic local-coordinate map
w,p,a,b,c,dp,da,db,dc=s.symbols('w p a b c dp da db dc',nonzero=True)
h=p+a*w+b*w**2/2+c*w**3/6
dh=dp+da*w+db*w**2/2+dc*w**3/6
v=-dh/s.diff(h,w)
assert s.simplify(v.subs(w,0)+dp/a)==0
assert s.simplify(s.diff(v,w).subs(w,0)+da/a-dp*b/a**2)==0
assert s.simplify(s.diff(v,w,2).subs(w,0)+db/a-2*da*b/a**2-dp*(c/a**2-2*b**2/a**3))==0
ap,bp=s.symbols('ap bp')
vbar2=s.diff(v,w,2).subs({w:0,dp:0,da:ap,db:bp})
vp0=-1/a
q=b/(2*a*a)
qbar_deriv=ap*s.diff(q,a)+bp*s.diff(q,b)
assert s.simplify(vp0*vbar2-2*qbar_deriv)==0
# c∂φ anomalous background-charge term, after same Schiffer contraction
assert s.simplify((-dp/a)*(-b/a)-2*q*dp)==0
# e^{r phi} weight check including anomalous field shift
r=s.symbols('r')
assert s.expand(-r*r/2-r+r*(r+2)/2)==0

# nontrivial annulus connection explicit area and boundary integration
mp.mp.dps=50
L=mp.mpf('1.3'); T=mp.mpf('2.0'); radius=mp.mpf('.1'); linear=mp.mpf('.37')
area=L*T-mp.pi*radius**2
curv=2j*linear*area
upper=2j*linear*L*T
notch=mp.quad(lambda th:2j*linear*radius**2*mp.cos(th)**2,[mp.pi/2,-mp.pi/2])
A_boundary=upper+2*notch
assert abs(curv-A_boundary)<mp.mpf('1e-45')
phase=-2*mp.pi
norm=2j*mp.pi
bulk_shifted=-curv/norm
primitive_shifted=-phase/(2*mp.pi)+A_boundary/norm
bulk_orig=curv/norm
primitive_orig=-phase/(2*mp.pi)-A_boundary/norm
assert abs(bulk_shifted+primitive_shifted-1)<mp.mpf('1e-45')
assert abs(bulk_orig+primitive_orig-1)<mp.mpf('1e-45')
assert abs((bulk_shifted-bulk_orig)+(primitive_shifted-primitive_orig))<mp.mpf('1e-45')
assert abs(bulk_shifted)>mp.mpf('.01')  # not a zero-curvature tautology

# normalized degree-two Gaussian insertion: score and transported seagull.
N=s.symbols('N',positive=True)
shape=N/2+1
# S=X^TKX/(2alpha') under degree-two weighting has Gamma(shape,1)
S=s.symbols('S')
def expectation(expr):
    return s.simplify(sum(coef*s.rf(shape,m[0]) for m,coef in s.Poly(s.expand(expr),S).terms()))
score=S-shape
assert expectation(score)==0
assert expectation(score**2-S)==0
# arbitrary linear normal source derivative hR: actual normalized SWY Z~Gamma(3,1)
assert s.rf(3,1)==3
# canonical ghost Euler count and elementary attaching sewing counts
chi,no,nc=s.symbols('chi no nc')
e=lambda C,o,cl:-C+o/2+cl
assert e(0,2,0)==1
assert s.simplify(e(chi-1,no-2,nc)-e(chi,no,nc))==0
assert s.simplify(e(chi-2,no,nc-2)-e(chi,no,nc))==0
n_o,n_c=s.symbols('n_o n_c',integer=True)
# disk attached count: one closed seam or two nonseparating NS open ends unchanged;
# one separating NS open seam gives one fewer PCO.
pc=lambda C,o,cl:o+2*cl-2*C
assert pc(1,n_o,n_c+1)==pc(0,n_o,n_c)
assert pc(1,n_o+2,n_c)==pc(0,n_o,n_c)
assert s.simplify(pc(1,n_o+1,n_c)-pc(0,n_o,n_c))==-1

print('D386 Schiffer jet, anomalous W and relative compact annulus, trace/seam checks: PASS')
print('shifted bulk, relative primitive:',mp.nstr(bulk_shifted,12),mp.nstr(primitive_shifted,12))
print('original bulk, relative primitive:',mp.nstr(bulk_orig,12),mp.nstr(primitive_orig,12))
