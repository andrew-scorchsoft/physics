"""D405: local oriented-wall tests and published type-0 benchmark.
Requires mpmath and SymPy.  Not a complete physical string amplitude.
"""
import mpmath as m
import sympy as s

m.mp.dps = 40

# (1) Pullback exact countercontrol (normal/tangent coordinate).
# W = Ft dt + Fu du.  Straightening t to n=t-T(u) does not eliminate
# T_prime Ft: that is part of the *new* tangent component.
u,n,t = s.symbols("u n t", real=True)
T = 1 + u + u**2/3
Ft = t + 2*u
Fu = 3*t - u
old = (Fu+Ft*s.diff(T,u)).subs(t,T)
# independent one-form coordinate transformation
transformed = s.expand(Fu.subs(t,n+T)+Ft.subs(t,n+T)*s.diff(T,u))
assert s.simplify(transformed.subs(n,0)-old)==0
wrong = Fu.subs(t,T)
assert s.integrate(old-wrong,(u,0,1)) == s.Rational(11,3)
# Stokes check reversed orientation on actual one-form.
# dW=(partial_t Fu-partial_u Ft) dt wedge du
assert s.diff(Fu,t)-s.diff(Ft,u)==1
# top edge integral from u=0..1; lower edge and two vertical sides
upper = s.integrate(old,(u,0,1))
lower = s.integrate(Fu.subs(t,0),(u,0,1))
right = s.integrate(Ft.subs(u,1),(t,0,T.subs(u,1)))
left = s.integrate(Ft.subs(u,0),(t,0,T.subs(u,0)))
# dt wedge du orientation: boundary lower t=0 directed decreasing u,
# upper t=T directed increasing u, right u=1 decreasing t, left increasing t.
assert s.simplify(upper-lower-right+left-s.integrate(T,(u,0,1)))==0
print("Pullback exact: deleting tangent term after flattening causes",s.integrate(old-wrong,(u,0,1)))

# (2) Source-calibrated boundary diagnostic. D404 units, avoid inferring
# full physical result; second vertex has a coordinate tangent even for t'=0.
L=s.symbols("L", positive=True)
u0=2*s.atan(1/(2*L))
J=2*s.cot(u0)-s.pi+2*u0
pure=8*J
secondary=12*J+4*(s.pi-2*u0)
assert s.simplify(s.limit(pure-16*L,L,s.oo)+8*s.pi)==0
assert s.simplify(s.limit(secondary-24*L,L,s.oo)+8*s.pi)==0
assert s.simplify(s.limit((secondary-4*(s.pi-2*u0))-24*L,L,s.oo)+12*s.pi)==0
print("D404 local controls: 16L-8pi; 24L-8pi; omit tangent -> 24L-12pi")

# (3) Type 0 (Barman et al, 2606.06596v1, (B.26–B.29)).
# Reconstruct derivative in two independent ways: exact theta derivative,
# and product quotient from (B.27). This uses the published NS correlators,
# not any of the IIB routines. Arguments here have periods 1,it; v=e^-2pi t.
def theta(j,x,v):
    return m.jtheta(j,m.pi*x,m.sqrt(v))

def ratio(up,uc,v):
    return theta(3,up-uc,v)*theta(1,up+uc,v)/(theta(3,up+uc,v)*theta(1,up-uc,v))

def B(up,v):
    return theta(3,0,v)**2*theta(2,up,v)*theta(4,up,v)/(theta(1,up,v)*theta(3,up,v))

errs=[]
for vs in ("0.001","0.015","0.12","0.5","0.8"):
    v=m.mpf(vs)
    for xs in ("0.09","0.17","0.29","0.38"):
        x=m.mpf(xs)
        # derivative from finite difference; check independent exact formula
        eps=m.mpf("1e-10")
        derivative=(ratio(x,eps,v)-ratio(x,-eps,v))/(2*eps)
        expected=2*m.pi*B(x,v)
        err=abs(derivative-expected)/max(1,abs(expected))
        errs.append(err)
assert max(errs)<m.mpf("1e-15")
print("NS reflected ghost ratio: 20 controls max rel error",m.nstr(max(errs),8))

# (4) Independent small-v boundary integral (6.23–25) at leading alpha.
# K0*g(d-c) = 1/(2*pi) * int_{beta=1}^{1/(2L)} dv/dbeta *
#            (v^-3/2-2/v)*cot(2atan(beta)) dbeta.
# Use exact leading chart, not claimed finite-stub correction.
def dc_chart(A,L):
    lo=1/(2*L)
    k=1/(4*A**2*L**2*(1+1/(4*L**2))**2)
    def integrand(b):
        v=k*(b+1/b)**2
        dv=2*k*(b+1/b)*(1-1/b**2)
        return dv*(v**(-m.mpf("1.5"))-2/v)*(1-b*b)/(2*b)/(2*m.pi)
    integral=-m.quad(integrand,[lo,m.sqrt(lo),1])
    # Independently integrate both powers by rational partial fractions.
    i1=A*(4*L**2-(4*L**2+1)*m.log(2*L)-1)/(2*L)
    i2=4*L+8*m.atan(lo)-2*m.pi-1/L
    exact=-(i1+i2)/(2*m.pi)
    target=A*L/m.pi*(m.log(2*L)-1)-2*L/m.pi+1
    assert m.almosteq(integral,exact,rel_eps=m.mpf("1e-34"))
    return integral,target,exact-target

for A,ell in [(m.mpf(8),m.mpf(200)),(m.mpf(12),m.mpf(500)),(m.mpf(20),m.mpf(10000))]:
    integral,target,err=dc_chart(A,ell)
    print("NS d-c boundary A,L=",A,ell,"exact leading chart minus displayed truncated ledger",m.nstr(err,10))
    # This is only the leading-chart tail. O(A^-1) corrections to
    # (4.20) are not included either here or in displayed (6.25).

# (5) Sum their published independent terms before evaluating any cutoff.
a,l,p,z=s.symbols("a l p z", positive=True)
terms=[z,a*l/p*(s.log(2*l)-1)-2*l/p+1,-a*l/p*s.log(2*l),l/p-s.Rational(1,2),-z,a*l/p,l/p]
assert s.simplify(sum(terms))==s.Rational(1,2)
# Deliberately double-count the (d-c) curved boundary as if R PCO had moved.
I=s.symbols("I_R")
assert s.simplify(sum(terms)+I)==s.Rational(1,2)+I
# 6.40 OSG integrand is the same shape as the theta-independent rational
# D404 auxiliary test, but the paper's signs are its own normalisation.
b=s.symbols("b",positive=True)
kernel=(1-b*b)**2/(b*b*(1+b*b))
primitive=-1/b+b-4*s.atan(b)
assert s.simplify(s.diff(primitive,b)-kernel)==0
aux = (2*L-1/(2*L)-s.pi+4*s.atan(1/(2*L)))/(2*s.pi)
assert s.simplify(s.limit(aux-L/s.pi,L,s.oo)+s.Rational(1,2))==0
print("Minimal 0A ledger = 1/2 K0^-1; OSG integral verifies L/pi - 1/2")

# (6) Actual D404 raw Ramond ground projection but a deliberately modelled
# change of the seam (not the thesis's finite-stub interpolation).
# If fitting actual compensation, do NOT fit kappa to the +272/3.
# All quantities finite for u0>0 and the deformation vanishes at endpoints.
for A,lam in [(m.mpf(10),m.mpf(2)),(m.mpf(100),m.mpf(100)),
              (m.mpf(1000),m.mpf(1000))]:
    Lm=A*lam
    e=2*m.atan(1/(2*Lm))
    shape=lambda x:(1-m.sin(e)/m.sin(x))/A**2
    tang=lambda x:m.sin(e)*m.cos(x)/(A**2*m.sin(x)**2)
    intervals=[e,m.sqrt(e),m.pi/2,m.pi-m.sqrt(e),m.pi-e]
    moved=m.quad(lambda x:-8*m.pi*m.cot(x)*tang(x),intervals)
    horizontal=m.quad(lambda x:-8*m.pi*shape(x)/m.sin(x)**2,intervals)
    exact=-8*m.pi/A**2*(m.cot(e)+m.sin(e)*m.log(m.tan(e/2)))
    assert m.almosteq(moved,horizontal,rel_eps=m.mpf("1e-34"))
    assert m.almosteq(moved,exact,rel_eps=m.mpf("1e-34"))
    print("Ground seam deformation A,lambda=",A,lam,"raw shift",m.nstr(moved,10))

# (7) Published type 0B closed-source pair arithmetic, not an individual
# open-channel spectrum. Neither the isolated R term nor gluing signs are
# constrained by the closed-sector sum.
h_11,h_12,h_21,h_22=s.symbols("H_NN H_NR H_RN H_RR")
H=s.Matrix([[h_11,h_12],[h_21,h_22]])
Bplus=s.Matrix([1,1]); Bminus=s.Matrix([1,-1]); BA=s.Matrix([s.sqrt(2),0])
Btot=Bplus+Bminus
assert s.expand((Btot.T*H*Btot)[0] - 2*(BA.T*H*BA)[0])==0
assert s.expand((Bplus.T*H*Bminus)[0])!=0
print("0B source pair sums to 2 times 0A annulus; individual open-channel terms not fixed")
