"""D370 exact direct scalar threshold and active DBI checks."""
import sympy as S
import mpmath as mp
h,s,x,y,b=S.symbols('h s x y b', positive=True)
T=S.diff(1/(h*h+s*s),h,4)/16
u=S.factor(-2*h**3*S.diff(T,h))
expect=30*h**4*(s*s-3*h*h)*(3*s*s-h*h)/(h*h+s*s)**6
assert S.simplify(u-expect)==0
assert S.simplify((6*S.diff(T,h)+2*h*S.diff(T,h,2)).subs(s,0)/T.subs(s,0)-48/h)==0
assert S.integrate((s*s*expect).subs(h,1),(s,0,S.oo))==0
# Derive the active constant-flux DBI root and tangent Hessian.
B=S.Matrix([[0,b,0,0],[-b,0,0,0],[0,0,0,-b],[0,0,b,0]])
M=S.eye(4)+B
assert B*B==-b*b*S.eye(4)
assert S.factor(M.det())==(1+b*b)**2
assert (S.simplify((M.inv()+M.inv().T)*(1+b*b)/2-S.eye(4)))==S.zeros(4)
root=S.sqrt(1+2*(x+y)+(x-y)**2)
assert S.simplify(S.powdenest(S.factor(S.diff(root,y).subs(y,0)),force=True)-(1-x)/(1+x))==0
assert S.simplify((1+S.powdenest(S.factor(S.diff(root,y).subs(y,0)),force=True))/2-1/(1+x))==0
assert S.simplify((1-S.powdenest(S.factor(S.diff(root,y).subs(y,0)),force=True))/2-x/(1+x))==0
assert S.series(1/(1+b*b),b,0,4).removeO()==1-b*b
assert S.series((1+b*b)*(S.atan(b)/b)**2,b,0,4).removeO()==1+b*b/3
# Check Gaussian Fourier tested threshold via independent direct rational
# profile quadrature vs integrated marked radial integral. h is cutoff H.
mp.mp.dps=50
pi=mp.pi
for H in [mp.mpf('.03'),mp.mpf('.2'),mp.mpf('1.1')]:
    # Unit d² C_L. Gaussian test ψ(s) = G_a, Fourier exp(-aW²).
    a=mp.mpf('.11')
    def B(z): return 30*H**4*(z*z-3*H*H)*(3*z*z-H*H)/(H*H+z*z)**6
    # Integrate s=sqrt(h) variable directly to resolve sign changes.
    raw=4*pi*(4*pi*a)**(-mp.mpf('1.5'))*mp.quad(
         lambda z:z*z*B(z)*mp.exp(-z*z/(4*a)),[0,H/mp.sqrt(3),H,mp.sqrt(3)*H,1,mp.inf])
    fourier=2*H**3/(64*pi)*4*pi*mp.quad(lambda r:r**6*mp.exp(-a*r*r-H*r),[0,1,mp.inf])
    assert abs(raw-fourier)<mp.mpf('1e-35'),(H,raw,fourier)
# Exact H^-1 absolute mass scaling and signed cancellation.
def density(v):return 30*v*v*(v*v-3)*(3*v*v-1)/(1+v*v)**6
nodes=[0,1/mp.sqrt(3),1,mp.sqrt(3),mp.inf]
abs0=mp.quad(lambda v:abs(density(v)),nodes)
assert abs(mp.quad(density,nodes))<mp.mpf('1e-42') and abs0>0
# The relative edge coefficient Δ_n/√g at H=√a u is independent of small g.
for n in range(3):
    uval=mp.mpf('.8'); base=mp.gamma(mp.mpf(n)+mp.mpf('1.5'))/2
    scaled=uval**3*mp.quad(lambda R:R**(6+2*n)*mp.exp(-R*R-uval*R),[0,1,mp.inf])/base
    check=[]
    for g in [mp.mpf('.05'),mp.mpf('.004')]:
        a=g/(16*pi**3); H=mp.sqrt(a)*uval; dC=g
        num=mp.quad(lambda r:r**(6+2*n)*mp.exp(-a*r*r-H*r),[0,1/mp.sqrt(a),mp.inf])
        den=mp.gamma(mp.mpf(n)+mp.mpf('1.5'))/(2*a**(mp.mpf(n)+mp.mpf('1.5')))
        check.append(dC*H**3*num/den/mp.sqrt(g))
    assert abs(check[0]-check[1])<mp.mpf('1e-35')
    assert abs(check[0]-4*pi**mp.mpf('1.5')*scaled)<mp.mpf('1e-35')
print("PASS: direct threshold rational/Schwartz Fourier tests, marked cutoff ratio, active DBI and mass-angle Hessians")
