"""D386: exact CP/R disk topology census, free split and Gamma endpoint checks.
No test of the missing physical complete marked boundary."""
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
import mpmath as m
import sympy as s
m.mp.dps=45

def census(c):
    # Connected unicyclic multigraph with V internal edges, loops included.
    # Count only necessary CP/R evenness, not every cyclic physical condition.
    maxmixed=0
    maxneutralcycle=0
    maxnum={'R_mixed':0,'R_neutral':0}
    for V in range(1,3+2*c):
        pairs=list(combinations_with_replacement(range(V),2))
        for es in combinations_with_replacement(pairs,V):
            seen={0}
            while True:
                new=seen|{b for a,b in es if a in seen}|{a for a,b in es if b in seen}
                if new==seen: break
                seen=new
            if len(seen)!=V: continue
            inc=[[int(a==v)+int(b==v) for a,b in es] for v in range(V)]
            deg=[sum(z) for z in inc]
            def parity(bits, ext=None):
                return all((sum(x*y for x,y in zip(bits,row))+
                            (ext.count(v) if ext else 0))%2==0
                           for v,row in enumerate(inc))
            cycles=[r for r in product((0,1),repeat=V) if any(r) and parity(r)]
            assert len(cycles)==1 # mod-2 cycle space dim 1
            r=cycles[0]
            # R edges are never bridges: verify by removal and connectivity.
            for i,b in enumerate(r):
                if not b: continue
                rest=es[:i]+es[i+1:]
                seen={0}
                while True:
                    new=seen|{b for a,b in rest if a in seen}|{a for a,b in rest if b in seen}
                    if new==seen: break
                    seen=new
                assert len(seen)==V
            for ext in combinations_with_replacement(range(V),2):
                for marks in combinations_with_replacement(range(V),c):
                    if any(deg[v]+ext.count(v)+2*marks.count(v)<3 for v in range(V)): continue
                    for mixed in product((0,1),repeat=V):
                        if not parity(mixed,ext): continue
                        nm=sum(mixed); nr=sum(a*b for a,b in zip(mixed,r))
                        maxmixed=max(maxmixed,nm)
                        maxneutralcycle=max(maxneutralcycle,sum((1-a)*b for a,b in zip(mixed,r)))
                        typ='R_mixed' if nr else 'R_neutral'
                        maxnum[typ]=max(maxnum[typ],2*nm-nr)
    return maxmixed,F(maxnum['R_mixed'],2),F(maxnum['R_neutral'],2),maxneutralcycle
for c in range(3):
    out=census(c)
    assert out==(c+1,F(2*c+1,2),F(c),c+1)
    print('closed marks',c,'mixed edge/R-mixed/R-neutral inverse and neutral cycle maxima',out,flush=True)

# Independent conditional Gamma expectation versus explicit h integration.
def gamma_endpoint(p,kappa,lam,j):
    az=3+p
    norm=m.gamma(kappa/2)
    f=lambda t:2*t**(kappa-1)*m.exp(-t*t)/norm
    return m.rf(az,j)*m.quad(lambda t:f(t)*(lam/(t+lam))**j*(t/(t+lam))**az,[0,1,m.inf])
for p,ss in ((m.mpf('0'),1),(m.mpf('-.5'),1),(m.mpf('-1.5'),1),(m.mpf('-2.5'),1)):
    k=7;kappa=k+ss-p;az=3+p
    for lam in (m.mpf('.1'),m.mpf(1),m.mpf(10),m.mpf(100)):
        vals=[gamma_endpoint(p,kappa,lam,j) for j in range(3)]
        coeff=m.gamma((kappa+az)/2)/m.gamma(kappa/2)
        for j,v in enumerate(vals):
            assert 0<v<=m.rf(az,j)*min(1,coeff*lam**(-az))+m.mpf('1e-39')
        assert abs(m.diff(lambda l:gamma_endpoint(p,kappa,m.exp(l),0),m.log(lam))+vals[1])<m.mpf('1e-37')
        assert abs(m.diff(lambda l:gamma_endpoint(p,kappa,m.exp(l),0),m.log(lam),2)-vals[2]+vals[1])<m.mpf('1e-37')
    # Integrate the explicit conditional Z law at fixed T.
    T=m.mpf('1.4');lam=m.mpf('1.2')
    for j in range(3):
        if az==m.mpf('.5'):
            # Change variable Z=u² to remove integrable Z^-1/2 endpoint.
            I=m.quad(lambda u:2*u**(2*az-1)*m.exp(-u*u*(1+lam/T))*(lam*u*u/T)**j,[0,1,m.inf])/m.gamma(az)
        else:
            I=m.quad(lambda z:z**(az-1)*m.exp(-z*(1+lam/T))*(lam*z/T)**j,[0,1,m.inf])/m.gamma(az)
        expect=m.rf(az,j)*(lam/(T+lam))**j*(T/(T+lam))**az
        assert abs(I-expect)<m.mpf('1e-39')
print('relative gR body at epsilon*L=1 endpoint factor',m.nstr(gamma_endpoint(0,8,1,0),16),flush=True)

# Free R short split h=c², M∝c. Exhaustively check first two h derivatives
# of the scalar coefficient and short endpoint at h=0.
h,L=s.symbols('h L',positive=True)
C=(1-s.exp(-L*h))/h
for j in range(3):
    assert s.simplify(s.limit(s.diff(C,h,j),h,0)-(-1)**j*L**(j+1)/(j+1))==0
    assert s.simplify(s.diff(h*C+s.exp(-L*h),h,j)-(1 if j==0 else 0))==0
assert s.simplify(s.diff(h*C+s.exp(-L*h),L))==0
# Explicit all-NS three raw inverse factors: logarithmic threshold model
mu=s.symbols('mu',positive=True)
expr=s.integrate(h*h/(h+mu)**3,(h,0,1))
assert s.simplify(s.limit(expr+s.log(mu),mu,0)+s.Rational(3,2))==0

# Exact 4+4 Grassmann toy fixture and proof-by-saturation to 8+8.
# Bitmask wedge algebra makes independence of arbitrary kinetic A explicit.
def wedge(p,q):
    z={}
    for a,x in p.items():
        for b,y in q.items():
            if a&b: continue
            inv=sum((b&((1<<i)-1)).bit_count() for i in range(8) if (a>>i)&1)
            z[a|b]=z.get(a|b,0)+(-1)**inv*x*y
    return {a:s.expand(x) for a,x in z.items() if x!=0}
a,b,c,d,e,f=s.symbols('a b c d e f')
A={(1<<i)|(1<<j):z for (i,j),z in zip(((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)),(a,b,c,d,e,f))}
X=s.Matrix([[1,2,0,-1],[0,2,1,2],[2,1,2,0],[1,-1,2,3]])
P=A|{(1<<i)|(1<<(4+j)):X[i,j] for i in range(4) for j in range(4) if X[i,j]}
term={0:1}
for j in range(4):term=wedge(term,P)
top=s.expand(term.get((1<<8)-1,0)/s.factorial(4))
assert top==X.det() # 4*3/2 even; for 8+8 sign also even.
print('D386 Gamma, free split, marginal diagnostic and odd saturation PASS')

# Scalar local-radius covariance: exact fixed-h radial total derivative
R,Z,a=s.symbols('R Z a',positive=True)
for n in range(4):
    density=h**2*R**(2*n+5)*Z**(2*n+6)*s.exp(-h*Z*R-a*Z**2*R**2)
    assert s.simplify(Z*s.diff(density,Z)-s.diff(R*density,R))==0
    assert s.simplify(Z*s.diff(Z*s.diff(density,Z),Z)-s.diff(R*s.diff(R*density,R),R))==0
assert s.simplify(s.gamma(5)*s.gamma(3)/(s.gamma(3)*s.gamma(s.Rational(7,2)))-64/(5*s.sqrt(s.pi)))==0
print('D386 local-radius h²R half-order diagnostic and exact radial transport PASS')
# First/second cut variation under exact inverse radial transport:
# F(Z,R*) = integral_0^{R*} rho_Z dR, ∂logZ F=R*rho.
# Along dR*/dlogZ = -R the derivative cancels, and second derivative too.
n=2
density=h**2*R**(2*n+5)*Z**(2*n+6)*s.exp(-h*Z*R-a*Z**2*R**2)
assert s.simplify(Z*s.diff(R*density,Z)-R*s.diff(R*density,R))==0
# Only first derivative of logZ enters the omitted kinetic chart piece.
Lambda,eps=s.symbols('Lambda eps',positive=True)
assert s.simplify(-Lambda/2*eps*s.Rational(64,5)/s.sqrt(s.pi)+32*Lambda*eps/(5*s.sqrt(s.pi)))==0
r=s.symbols('r',positive=True);k=7
assert s.simplify(3*Lambda*eps*r**(k-1)*s.exp(-r*r)/s.gamma(s.Rational(k,2))-8*Lambda*eps*r**6*s.exp(-r*r)/(5*s.sqrt(s.pi)))==0
# Numerical exact transformed endpoint, h=eps*u plus h>=H tail.
for e0 in ('0.003','0.001','0.0003'):
    e=m.mpf(e0);lam=m.mpf('.7');r0=1;Rstar=r0/e;k=7
    def endpoint(h0):
        z=m.exp(-lam*h0);ro=z*Rstar
        return (lam/2)*h0**3*ro**(k+3)*m.exp(-h0*ro-e**2*ro**2)
    val=m.quad(lambda u:e*endpoint(e*u),[0,1,10,1/e])+m.quad(endpoint,[1,10,m.inf])
    norm=m.gamma(m.mpf(k)/2)*e**(-k)
    asym=3*lam*e*r0**(k-1)*m.exp(-r0**2)/m.gamma(m.mpf(k)/2)
    assert abs(val/norm/asym-1)<m.mpf('.08')
print('D386 transported cutoff and analytic half-order boundary PASS')
# Physical fixed-U background derivative, including h^2 dh=eps^3 U^2 dU.
U=s.symbols('U',positive=True)
k=7
dens=eps**3*U**2*R**(k+2)*Z**(k+3)*s.exp(-eps*U*Z*R-eps**2*Z**2*R**2)
zphys=s.exp(-Lambda*eps*U)
Dphys=-eps*s.diff(dens.subs(Z,zphys),eps)/2
Dhold=(-eps*s.diff(dens,eps)/2).subs(Z,zphys)
extra=(Lambda*eps*U/2*s.diff(R*dens,R)).subs(Z,zphys)
assert s.simplify(Dphys-Dhold-extra)==0
print('D386 fixed physical-U chart source derivative PASS')
# Chiral ordinary disk screen/RR numerator and H'(0)=log2.
Q=s.symbols('Q')
assert s.simplify((2*s.pi*s.I/eps**2)*(eps**2*R*Q/(8*s.pi))+
                  s.I*(-2*s.pi/eps**2)*(eps**2*R*(Q-2*h)/(8*s.pi))-s.I*h*R/2)==0
H=lambda q:m.gamma((1-q)/2)/(m.sqrt(m.pi)*m.gamma(1-q/2))
assert abs(H(0)-1)<m.mpf('1e-42')
assert abs(m.diff(H,0)-m.log(2))<m.mpf('1e-42')
print('D386 restricted chiral finite-Q numerator cancellation PASS')
