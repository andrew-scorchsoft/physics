"""D361 toy moment/positive modular deformation checks; no string amplitude claim."""
import sympy as sp
import mpmath as mp

Q = sp.Rational

# Sharp lower and upper endpoints, convex interpolants and finite-energy infimum.
A, R, m2 = Q(5), Q(3), Q(20)
u = sp.sqrt(m2/A)
lower = [(0, A-m2/R**2), (R, m2/R**2)]
upper = [(u, A)]
def moments(spec, n):
    return [sum(w*x**j for x,w in spec) for j in range(n+1)]
for t in (Q(0), Q(1,3), Q(1,2), Q(1)):
    mix = [(x,w*(1-t)) for x,w in lower] + [(x,w*t) for x,w in upper]
    m0,m1,m_2 = moments(mix,2)
    assert m0==A and m_2==m2
    assert m1 == (1-t)*m2/R+t*sp.sqrt(A*m2)
for e in (Q(1,2), Q(1,10), Q(1,100)):
    w = (m2-A*e**2)/(R**2-e**2)
    m0,m1,m_2 = moments([(e,A-w),(R,w)],2)
    assert m0==A and m_2==m2 and m1>m2/R
    assert m1-m2/R == (A-w)*e*(1-e/R)

# Exact Vandermonde supports and PSD certificate through degree N.
for N in range(2,9):
    nodes = [Q(i,N+2) for i in range(1,N+2)]
    M = sp.Matrix([[x**k for x in nodes] for k in range(N+1)])
    v = M.inv()*sp.eye(N+1)[:,1]
    assert M*v == sp.eye(N+1)[:,1]
    all_nodes = nodes+[Q(1)]
    p = Q(1,len(all_nodes))
    # Fix threshold atom and use a positive perturbation margin.
    d = min(p/abs(w) for w in v if w!=0)/2
    baseline = moments([(x,p) for x in all_nodes],N)
    for sign in (-1,1):
        weights = [p+sign*d*w for w in v]+[p]
        assert all(w>0 for w in weights)
        m = moments(list(zip(all_nodes,weights)),N)
        assert [m[k]-baseline[k] for k in range(N+1)] == [sign*d if k==1 else 0 for k in range(N+1)]
        if N%2==0:
            h=N//2
            H = sp.Matrix([[m[i+j] for j in range(h+1)] for i in range(h+1)])
            L = sp.Matrix([[m[i+j+1]-m[i+j+2] for j in range(h)] for i in range(h)])
        else:
            h=(N-1)//2
            H = sp.Matrix([[m[i+j+1] for j in range(h+1)] for i in range(h+1)])
            L = sp.Matrix([[m[i+j]-m[i+j+1] for j in range(h+1)] for i in range(h+1)])
        assert H.is_positive_definite and L.is_positive_definite
        # Verify truncated coefficient expansion by the rational forward function.
        if N<=4:
            z=sp.Symbol('z')
            f=sum(w*z/(1-x*z) for x,w in zip(all_nodes,weights))
            ss=sp.series(f,z,0,N+2).removeO()
            assert all(ss.coeff(z,j+1)==m[j] for j in range(N+1))
assert sp.Matrix([[x**j for x in (Q(1,4),Q(1,2),Q(3,4))] for j in range(3)])*sp.Matrix([-10,16,-6])==sp.Matrix([0,1,0])
print("exact sharp interval, Vandermonde deformations and Hausdorff PSD: PASS")

# Independent numerical Fourier check of the bounded modular construction.
# q-series and standard Eisenstein Bessel coefficients, truncations at 24.
mp.mp.dps=55
S=mp.mpf('12.5')
NTERM=24
def sigma(k,p):
    return sum(mp.mpf(d)**p for d in range(1,k+1) if k%d==0)
def prep(y):
    y=mp.mpf(y)
    es0=y**S+mp.sqrt(mp.pi)*mp.gamma(S-mp.mpf('.5'))*mp.zeta(2*S-1)/(mp.gamma(S)*mp.zeta(2*S))*y**(1-S)
    esc=[4*mp.pi**S*mp.sqrt(y)/(mp.gamma(S)*mp.zeta(2*S))*k**(S-mp.mpf('.5'))*sigma(k,1-2*S)*mp.besselk(S-mp.mpf('.5'),2*mp.pi*k*y) for k in range(1,NTERM+1)]
    e4c=[240*sigma(k,3) for k in range(1,NTERM+1)]
    e0c=[2*sigma(k,-1)*mp.exp(-2*mp.pi*k*y) for k in range(1,NTERM+1)]
    def calc(a):
        q=mp.exp(2j*mp.pi*a-2*mp.pi*y)
        es=es0+sum(c*mp.cos(2*mp.pi*k*a) for k,c in enumerate(esc,1))
        e4=1+sum(c*q**k for k,c in enumerate(e4c,1))
        delta=q*mp.fprod((1-q**k)**24 for k in range(1,NTERM+1))
        H=2*y**12*mp.re(delta*mp.conj(e4**3))/es
        B=2+mp.pi*y/6-mp.log(y)/2+sum(c*mp.cos(2*mp.pi*k*a) for k,c in enumerate(e0c,1))
        return B,H
    return calc

# Check modular S invariance and periodicity numerically at an interior point.
tau=mp.mpc('.17','1.45')
tauS=-1/tau
vals=prep(mp.im(tau))(mp.re(tau))
valsS=prep(mp.im(tauS))(mp.re(tauS))
valsT=prep(mp.im(tau))(mp.re(tau)+1)
for x,y,z in zip(vals,valsS,valsT):
    assert abs(x-y)<mp.mpf('1e-30') and abs(x-z)<mp.mpf('1e-45')
print("modular scalar check at S,T transformed points: PASS")

# Compare +/- lambda, with an unchanged threshold atom and m0,m2.
p=mp.mpf(1)/4
eps=mp.mpf(1)/128
ts=[mp.mpf(i)/4 for i in range(1,5)]
v=[-10,16,-6,0]
lam=mp.mpf(100)
for y in (3,4,5):
    calc=prep(y)
    L=64
    ds=[]
    for i in range(L):
        a=mp.mpf(i)/L
        B,H=calc(a)
        R=B/(mp.mpf(5)/8)
        D=eps*R*mp.tanh(lam*H/(eps*R))
        ds.append(D)
        for sign in (-1,1):
            ws=[p+sign*D/R*w for w in v]
            assert min(ws)>0 and ws[-1]==p
            m0,m1,m2=[sum(w*(R*t)**j for w,t in zip(ws,ts)) for j in range(3)]
            assert abs(m0-1)<mp.mpf('1e-50')
            assert abs(m1-B-sign*D)<mp.mpf('1e-49')
            assert abs(m2-15*R**2/32)<mp.mpf('1e-48')
    c1=sum(d*mp.exp(-2j*mp.pi*i/L) for i,d in enumerate(ds))/L
    amp=c1*mp.sqrt(y)*mp.exp(2*mp.pi*y)
    assert abs(amp-lam)<mp.mpf('0.01')
    print(f"y={y} charge-one coefficient / (y^-1/2 exp(-2πy)): {mp.nstr(amp.real,14)}")
print("positive modular spectra with fixed other moments and both signs: PASS")
