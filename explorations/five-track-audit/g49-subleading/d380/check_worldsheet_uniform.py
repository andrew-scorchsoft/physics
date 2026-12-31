"""D380 fixed-cap uniform estimates; finite-dimensional spectral and integral checks.

Analytic proof in WORLD-SHEET-UNIFORM.md applies to the full scalar strip modes.
Numerical matrices are only tests of the energy/Schur-complement inequalities.
"""
import itertools, math
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
import sympy as sp

# Build two fixed positive cap DtN test matrices, each preserving a constant
# vector of the three zero modes. Random couplings to high modes are allowed.
# Ports of the two caps are indexed separately, 3 per cap.
rng=np.random.default_rng(380)
m=5
nport=6
n=nport*(m+1)
def idx(port,mode):return port*(m+1)+mode
zeros=[idx(p,0) for p in range(nport)]
high=[idx(p,k) for p in range(nport) for k in range(1,m+1)]
cap=np.zeros((n,n))
for ports in (range(3),range(3,6)):
    ids=[idx(p,k) for p in ports for k in range(m+1)]
    Nc=len(ids)
    const=np.zeros(Nc);const[::m+1]=1.
    P=np.eye(Nc)-np.outer(const,const)/np.dot(const,const)
    F=rng.normal(size=(Nc+3,Nc))@P
    cap[np.ix_(ids,ids)]=F.T@F

def matrices(length):
    # k_n=n (units W=pi). E0 includes exact low strip energy and
    # diagonal high-mode energies; E+/E- differ by a port reflection.
    E0=cap.copy()
    plus=np.zeros((n,n));minus=np.zeros((n,n))
    for p,L in enumerate(length):
        ia,ib=idx(p,0),idx(p+3,0)
        E0[ia,ia]+=1/L;E0[ib,ib]+=1/L
        E0[ia,ib]-=1/L;E0[ib,ia]-=1/L
        for k in range(1,m+1):
            ia,ib=idx(p,k),idx(p+3,k)
            u=k*L
            q=math.exp(-u) if u<746 else 0.
            diag=k*(1+q*q)/(1-q*q)
            off=-2*k*q/(1-q*q)
            E0[ia,ia]+=diag;E0[ib,ib]+=diag
            plus[ia,ib]=plus[ib,ia]=off
            minus[ia,ib]=minus[ib,ia]=off*(-1)**k
    return E0,E0+plus,E0+minus

def schur(M):
    z=np.array(zeros);h=np.array(high)
    return M[np.ix_(z,z)]-M[np.ix_(z,h)]@np.linalg.solve(M[np.ix_(h,h)],M[np.ix_(h,z)])

def check_matrix(length):
    E0,Ep,Em=matrices(length)
    # Remove common constant by fixing first zero coordinate.
    keep=[j for j in range(n) if j!=zeros[0]]
    F=[X[np.ix_(keep,keep)] for X in (E0,Ep,Em)]
    eps=1/math.cosh(min(length)) if min(length)<700 else 0
    for mat in F[1:]:
        lam=eigh(mat,F[0],eigvals_only=True)
        assert max(abs(lam-1))<=eps+2e-8
    f=[schur(X)[1:,1:] for X in (E0,Ep,Em)]
    for mat in f[1:]:
        lam=eigh(mat,f[0],eigvals_only=True)
        assert max(abs(lam-1))<=eps+1e-7
    # Test bilinear inverse bound in neutral quotient for actual vectors:
    # random quotient loads include potentially large low-mode response.
    A,B,C=F
    h=rng.normal(size=len(keep));j=rng.normal(size=len(keep))
    v=np.linalg.solve(A,h);w=np.linalg.solve(A,j)
    cov0=math.sqrt((h@v)*(j@w))
    diff=abs(h@(np.linalg.solve(B,j)-np.linalg.solve(C,j)))
    assert diff/cov0 <= 2*eps/(1-eps)**2+5e-8
    print("lengths",length,"epsilon",eps,"relative inverse sample",diff/cov0)

for L in ((2.,3.,4.),(4.,1000.,1000000.),(5.,100.,10000.)):
    check_matrix(L)

# Scalar largest-empty-gap separation, all insertion counts <=4.
# Also test Dirichlet strip mode Green and source transfer explicit bounds.
for L in (2.,10.,60.):
    for count in range(5):
        for _ in range(20):
            x=np.r_[0.,np.sort(rng.uniform(0,L,size=count)),L]
            j=np.argmax(np.diff(x));gap=x[j+1]-x[j];cut=(x[j+1]+x[j])/2
            assert gap>=L/(count+1)-1e-12
            for p in x[1:-1]:
                assert abs(p-cut)>=L/10-1e-12
                dist=(L-p) if p<cut else p
                assert dist>=L/5-1e-12
                for k in range(1,8):
                    # transfer from far port
                    f=(math.exp(-k*dist)-math.exp(-k*(2*L-dist)))/(1-math.exp(-2*k*L))
                    assert abs(f)<=math.exp(-k*dist)/(1-math.exp(-2*k*L))+1e-14
            left=[p for p in x[1:-1] if p<cut]
            right=[p for p in x[1:-1] if p>cut]
            for a,b in itertools.product(left,right):
                assert b-a>=L/5-1e-12
                for k in range(1,8):
                    # g_n in stable exponential form
                    g=math.exp(-k*(b-a))*(1-math.exp(-2*k*a))*(1-math.exp(-2*k*(L-b)))/(2*k*(1-math.exp(-2*k*L)))
                    assert g <= math.exp(-k*(b-a))/(2*k*(1-math.exp(-2*k*L)))+1e-14
print("Largest-gap and exact modal estimates pass.")

# Graph matrix for ordinary theta and one extra internal edge on split disk.
# The extra edge is nonbridge. Its flow vector can be primitive (1,0),
# (0,1), or (1,±1); all are covered by positive rank-one update.
T,beta,t1,t2,t3=sp.symbols("T beta t1 t2 t3",positive=True)
Y=sp.Matrix([[t1+t3,t3],[t3,t2+t3]])
D=sp.expand(Y.det())
for v in (sp.Matrix([1,0]),sp.Matrix([0,1]),sp.Matrix([1,1]),sp.Matrix([1,-1])):
    DD=sp.expand((Y+beta*v*v.T).det())
    assert sp.expand(DD-D-beta*(v.T*Y.adjugate()*v)[0])==0
    # For comparable core t_i>=T, adj(Y)>=T I (Y>=T I).
    a=sp.Poly(DD-D,beta).coeff_monomial(beta)
    assert min(sp.Poly(a,t1,t2,t3).coeffs())>=0
    assert a.subs({t1:T,t2:T,t3:T})>=T
# Uniform beta-integrated determinant bound; actual 2-loop D3 power.
integral=sp.integrate(1/(T*T*(T+beta)**2),(beta,0,sp.oo))
assert integral==T**-3
R=sp.symbols("R",positive=True)
assert sp.integrate(T**-2,(T,R,sp.oo))==1/R
print("Comparable core + arbitrary extra pole proper-time tail: exact powers.")

# Explicit derivative-moment bookkeeping for the two-node local pair and
# the three F^4 vertices with one pole line. Loops contract 2m powers.
for degree in (10,12):
    for m in range(degree//2+1):
        ext=degree-2*m
        if ext>10:continue
        j=(10-ext)//2
        assert -m+j == (10-degree)//2
print("All Gaussian numerator coefficient powers checked.")

# All-ratio ordered theta integral bound (exact upper surrogate in u).
# ∫_(T>=t2) (T U)^-2 dT=1/(t2 U²). Change t2=v U, v∈[1/2,1],
# d t2 d t3=U dU dv: <= int(U>=2R) U^-2 dU * log2.
u,v=sp.symbols("u v",positive=True)
assert sp.integrate(u**-2,(u,2*R,sp.oo))*sp.integrate(1/v,(v,sp.Rational(1,2),1))==sp.log(2)/(2*R)
# In the non-dangerous series-rail region, length multiplicity <=2U.
for a,b,s,beta0 in [(2,3,1000,1),(1000,3,1000,8),(2,1000,3,1e5),(3,3,3,3),(2,3,1000,1000)]:
    c=s+beta0
    T0=max(a,b,c);U=a+b+c-T0
    tree=sum(sorted((s,beta0,min(a,b)))[:2])
    nondanger=(c!=T0 or min(s,beta0)<=a+b)
    if nondanger:assert tree<=2*U
    else:assert c==T0 and min(s,beta0)>a+b
    # Positive trace bound; min eigenvalue >= U/6.
    y=np.array([[a+c,c],[c,b+c]],float)
    assert np.linalg.eigvalsh(y)[0]>=U/6
# Matched dangerous subgraph logarithmic tail exact.
assert sp.integrate((1+sp.log(u))/u**2,(u,1,sp.oo))==2
print("All-ratio local pair, non-dangerous series update and matched dangerous logarithmic moment pass.")
