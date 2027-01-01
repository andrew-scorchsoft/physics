"""Finite-stub projected scalar/auxiliary source jets and field-frame countertests.

Analytic C-O free-field ratios using actual M1,M2 Möbius germs in D405.
These are one-closed disc state probes at those germs, not the complete
two-closed/open zero-mode map or a global Batalin–Vilkovisky chain.
"""
import sympy as s
b,A,al,L,f,w,x = s.symbols('b A alpha L f w x', real=True, positive=True)
H=1+b*b
K=b+L*f
D=1-b*L*f
germs=[(-b,(D*w-A*b)/(A+K*w)),(b,(D*w+A*b)/(A-K*w))]
# Physical translation operator W=cV, V=e^-phi psi, weight V=1.
# With closed at +i,-i, physical one-open amplitude independent of x:
# bc factor ccc=(x-i)(x+i)2i, Wick/superghost part ∝ [(i-x)(x+i)]^-1.
I=s.I
G=2*I*(1+x*x)
matter=1/((I-x)*(x+I))
assert s.simplify(G*matter+2*I)==0
assert s.simplify(s.diff(matter,x)/matter+2*x/(1+x*x))==0
# Auxiliary vertex U=c∂c M, M=e^-2phi ∂xi, also weight M=1.
# Closed raised side at σi: surviving η ghost contribution; ghost correlator
# c∂c c∼-(x+σi)^2, superghost/η factors ∼(x+σi)^-2.
for sig in [-1,1]:
    ghost=-(x+sig*I)**2
    am=(x+sig*I)**-2
    assert s.simplify(ghost*am+1)==0
    assert s.simplify(s.diff(am,x)/am+2/(x+sig*I))==0

rphi=[]; raux={}
for j,(x0,z) in enumerate(germs):
    orientation=2*j-1
    rho=s.factor(s.diff(z,w).subs(w,0))
    dlog=s.factor(s.diff(z,w,2).subs(w,0)/rho)
    assert s.simplify(z.subs(w,0)-x0)==0
    assert s.simplify(rho-H/A)==0
    r=s.factor((dlog-2*x0*rho/(1+x0*x0)).subs(A,al*L))
    assert s.simplify(r-orientation*2*f/al)==0
    # opposite ∂c V is the other term in ∂W; cancel exactly.
    rg=s.factor((-dlog+2*x0*rho/(1+x0*x0)).subs(A,al*L))
    assert s.simplify(r+rg)==0
    rphi.append(r)
    for sig in [-1,1]:
        ra=s.simplify((dlog-2*rho/(x0+sig*I)).subs(A,al*L))
        expected=orientation*2*f/al+2*I*sig/(al*L)
        assert s.simplify(ra-expected)==0
        # c∂²c M is opposite source jet in full derivative ∂U.
        rag=s.simplify((-dlog+2*rho/(x0+sig*I)).subs(A,al*L))
        assert s.simplify(ra+rag)==0
        raux[j,sig]=ra
    # Ratios may be averaged only diagnostically; the raw U source is side-odd.
    assert s.simplify((raux[j,1]+raux[j,-1])/2-r)==0
    amp=s.symbols('A_U')
    raw_average=s.simplify((-amp*raux[j,1]+amp*raux[j,-1])/2)
    assert s.simplify(raw_average+2*I*amp/(al*L))==0
print("Exact finite-stub descendant source jets (left/right):",rphi)
print("Auxiliary core source jets: ±2f/α+2iσ/(αL); *ratio* average = boson.")
print("Raw side-averaged U source is zero; raw side-averaged U-core descendant has −2i A_U/(αL), no f/α.")

# One Siegel matter+superghost descendant c L_-1 V has norm ratio 2,
# whereas L1 L_-1(cV) = 2 L0(cV)=0; do not equate them.
# Illustrative product of isolated level-one source jets:
isol=s.factor(rphi[0]*rphi[1]/2)
assert isol==-2*f*f/al**2
# If testing first-massive modes in a collar with damping Q, this can
# have finite endpoint-layer moment. D405 shape profile f=1/2+e(s−1)^2/s^3.
z,e,r=s.symbols('z e r',real=True)
F=s.Rational(1,2)+e*(z-1)**2/z**3
moment=s.integrate(s.expand(F**2/z**2),(z,1,s.oo))
assert s.simplify(moment-(s.Rational(1,4)+e/12+e**2/105))==0
assert s.expand(-16*r*moment)==-4*r-s.Rational(4,3)*r*e-s.Rational(16,105)*r*e**2
print("Isolated descendant-pair projection:",isol)
print("If multiplied by net 8 trace and L/x² collar density, D405 shape moment is",s.expand(-16*r*moment))
print("Not a physical Jacobian: complete Virasoro derivative cancels the local source jet.")

# The actual pure-background Ward equation uses f1 ∂φW0 = ∂φW1−∂xW1.
# Let two labelled waves be S=t_p exp(i p·x)+t_k exp(i k·x).
# Source-frame redefinition φ'=(1+gs c S)φ leaves W(φ'=0)=W(φ=0)
# but changes the corrected one-open response by −c S∂W0.
p,k,ap,ak,c,B=s.symbols('p k ap ak c B',real=True)
Sv=ap+ak
dW=I*B*(p*ap+k*ak)
mix=s.expand(-c*Sv*dW).coeff(ap,1).coeff(ak,1)
assert s.simplify(mix+I*B*c*(k+p))==0
# Ten dimensions: f1 trace shift −10c, no effect on φ=0 two-closed/phase data.
print("Two-labelled-source changed open response coefficient:",mix)

# Pure auxiliary Gaussian at a fixed admissible analytic contour.
# exponent - (K0+g*s*k0)U²/(2g)+(T+p0*s)U;
# density 1+g*s*j. Work to O(g*s) relative to s=0.
K0,g,src,k0,T,p0,j,eta,gamma=s.symbols('K0 g src k0 T p0 j eta gamma',nonzero=True)
logZ=lambda p,T,k,j: g*src*(j-k/(2*K0)+T*p/K0)
orig=logZ(p0,T,k0,j)
# U=V+g*s*eta shifts p0 -> p0-K0*eta and explicit T*g*s*eta.
trans=logZ(p0-K0*eta,T,k0,j)+g*src*T*eta
assert s.simplify(orig-trans)==0
# U=(1+g*s*gamma)V: k0→ k0+2K0 gamma, j→j+gamma.
res=logZ(p0,T,k0+2*K0*gamma,j+gamma)
assert s.simplify(orig-res)==0
print("Invariant marked Gaussian coefficient:",s.simplify(orig/(g*src)))
print("All analytic bosonic measure checks passed.")
