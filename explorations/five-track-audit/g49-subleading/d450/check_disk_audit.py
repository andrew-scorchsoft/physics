"""D450 independent on-shell two-scalar disk checks.
Exact symbolic identities and independent numerical collar evaluation.
No full charged SFT amplitude, no proof of physical Ward/source transport.
"""
import sympy as s
import mpmath as m

r, x, d = s.symbols("r x d", positive=True)
z = (1-s.sqrt(r))/(1+s.sqrt(r))
A = z**x*(1-x*(1+r)/(2*s.sqrt(r)))/(1-r)**2
B = x*z**x/(2*s.sqrt(r)*(1-r))
PA = z**x*(1+r)/(2*(1-r))
PB = -z**x/2
V = z**x/(1-r)
for expression in (s.diff(PA,r)-A, s.diff(PB,r)-B, PA-PB-V, s.diff(V,r)-A+B):
    assert s.simplify(s.factor(expression)) == 0
assert s.simplify((PA-PB-V).subs(r,d)) == 0
# Independently normalized PCO coefficient magnitude: DD current and ghost lower form.
alpha = s.symbols("alpha",positive=True)
scalar = (2*alpha)**(-s.Rational(1,2))
w0 = 1/(2*s.sqrt(alpha))
spin = 1/s.sqrt(2)
prefactor_A = scalar**2*alpha/2
prefactor_B = scalar*w0*alpha*alpha*spin
assert s.simplify(prefactor_A-s.Rational(1,4)) == 0
assert s.simplify(prefactor_B/prefactor_A-alpha) == 0
ghost = -s.Rational(1,4)*(-1/r-1/(1-r))*r*(1-r)
assert s.simplify(ghost-prefactor_A) == 0
# z coordinate, analytic continuation of the joined disk versus a finite hard cell.
zz = s.symbols("zz",positive=True)
A_z = -s.diff(zz**(x-1)+zz**(x+1),zz)/4
B_z = x*zz**(x-1)/2
V_z = (zz**(x-1)+2*zz**x+zz**(x+1))/4
assert s.simplify(A_z-B_z+s.diff(V_z,zz)) == 0
compact_A = -s.Rational(1,2)+(d**(x-1)+d**(x+1))/4
collar_B = d**x/2
assert s.simplify(s.diff(compact_A,x).subs(x,0)-(1/d+d)*s.log(d)/4) == 0
assert s.simplify(s.diff(collar_B,x).subs(x,0)-s.log(d)/2) == 0
assert s.simplify(compact_A+collar_B-V_z.subs(zz,d)+s.Rational(1,2)) == 0
# Actual W-disk normal-ordering and two cubic magnitude checks.
assert s.simplify(s.sqrt(alpha/8)*s.sqrt(alpha/2)*x/(2*alpha)-x/8)==0
# Actual SWY B.1 plumbing maps: a_s=4 alpha_s^2.
a_s,q=s.symbols("a_s q",positive=True)
y=s.symbols("y",real=True)
Zd=(a_s+q*(2*y-1))/(a_s-q*(2*y-1))
Zm=2*q*(2*y-1)/(a_s+q*(2*y-1))
rd=s.simplify(Zd.subs(y,0)/Zd.subs(y,1))
rm=s.simplify((Zm.subs(y,1)-Zm.subs(y,0))/(1-Zm.subs(y,0)))
assert s.simplify(rd-((a_s-q)/(a_s+q))**2)==0
assert s.simplify(rm-4*a_s*q/(a_s+q)**2)==0
root_rd=(a_s-q)/(a_s+q)  # a_s>q
root_rm=2*s.sqrt(a_s*q)/(a_s+q)
assert s.simplify((1-root_rd)/(1+root_rd)-q/a_s)==0
assert s.simplify((1-root_rm)/(1+root_rm)-((1-s.sqrt(q/a_s))/(1+s.sqrt(q/a_s)))**2)==0
assert s.simplify(B_z.subs(zz,q/a_s)/a_s-x*a_s**(-x)*q**(x-1)/2)==0
assert s.simplify((rd-rm).subs(q,1)-(a_s*a_s-6*a_s+1)/(a_s+1)**2)==0
# Mixed leading behavior uses q=t^2; the apparent q^-1/2 pole is regular in t.
t=s.symbols("t",positive=True)
rmt=rm.subs(q,t*t)
zmt=((1-t/s.sqrt(a_s))/(1+t/s.sqrt(a_s)))**2
sqrt_rmt=2*s.sqrt(a_s)*t/(a_s+t*t)
kernel_t=zmt**x*(1-x*(1+rmt)/(2*sqrt_rmt))/(1-rmt)**2*s.diff(rmt,t)
assert s.simplify(s.limit(kernel_t,t,0,dir="+")+2*x/s.sqrt(a_s))==0
# Direct separate numerical integration in the convergent half-plane.
m.mp.dps=45
def a_num(rr, xx):
    if rr == 0 or rr == 1: return m.mpf(0)
    zr = (1-m.sqrt(rr))/(1+m.sqrt(rr))
    return zr**xx*(1-xx*(1+rr)/(2*m.sqrt(rr)))/(1-rr)**2
def b_num(rr, xx):
    if rr == 0 or rr == 1: return m.mpf(0)
    zr = (1-m.sqrt(rr))/(1+m.sqrt(rr))
    return xx*zr**xx/(2*m.sqrt(rr)*(1-rr))
for xx in [m.mpf("2.25"),m.mpf("3.5"),m.mpc(3,.4)]:
    for cut in [m.mpf(".07"),m.mpf(".4"),m.mpf(".93")]:
        zr=(1-m.sqrt(cut))/(1+m.sqrt(cut))
        va=m.quad(lambda q: a_num(q,xx),[0,cut])
        vb=m.quad(lambda q: b_num(q,xx),[cut,1])
        vert=zr**xx/(1-cut)
        assert abs(va+vb-vert+m.mpf(".5")) < m.mpf("1e-20")
        # Omit vertical: a definite nonconstant error.
        assert abs(va+vb+m.mpf(".5")) > m.mpf("1e-8")
    assert abs(m.quad(lambda q: a_num(q,xx),[0,.5,1])+m.mpf(".5")) < m.mpf("1e-20")
    assert abs(m.quad(lambda q: b_num(q,xx),[0,.5,1])-m.mpf(".5")) < m.mpf("1e-20")
# SWY (2.11),(2.22): scalar mass normalization in unscaled OSFT fields.
Y = s.symbols("Y",real=True)
Ytilde = s.sqrt(2)*Y/(s.pi*s.sqrt(alpha))
assert s.simplify(Y**2/(4*s.pi**2*alpha)-Ytilde**2/8)==0
# Radial interpolation class independent check.
n=s.symbols("n",integer=True,nonnegative=True)
mn=s.gamma(n+2)/s.gamma(n+s.Rational(3,2))
for power, expected in [(-1,1),(1,n+1),(3,(n+1)*(n+2))]:
    ratio=s.gamma(n+s.Rational(3+power,2))/s.gamma(n+s.Rational(3,2))/mn*(n+1)
    assert s.simplify(s.expand_func(ratio)-expected)==0
p0,p1,p2=s.symbols("p0 p1 p2")
L=p0-p1+p2
assert s.expand(L+p1-p2-p0)==0
assert s.expand(L+2*p1-(p0+p1+p2))==0
assert s.expand(L+3*p1+3*p2-(p0+2*p1+4*p2))==0
print("All independent disk/PCO collar, mass normalization and interpolation checks passed")
