"""B.1 Schottky contour and ordinary mixed tadpole. Not full physical W2 mass."""
import mpmath as m
import sympy as S
m.mp.dps=45
r=S.symbols("r", positive=True)
A=S.symbols("A", positive=True)
Q=A*r*(1-r)/(2+r*(1-r))
q2=r*(2-r)/(1-r*r)
k=(1+r)/(2-r); om0=(1-r)/r
vp=2*S.sqrt(A)/2*(1-r)/(1+r); vm=2*S.sqrt(A)/2*r/(2-r)
assert S.factor(vp*vm-Q)==0
assert S.factor(q2*k-1/om0)==0
x=S.symbols("x")
T=((A+Q)*x-2*Q)/((A-Q)*x+2*Q)
assert S.factor(T.subs(x,r)-r)==0
assert S.factor(T.subs(x,1-r)-(1-r))==0
assert S.factor(S.diff(T,x).subs(x,1-r)-q2)==0

def data(alpha,Q):
    A=4*alpha*alpha
    r=(1-m.sqrt((A-9*Q)/(A-Q)))/2; rp=1-r
    q=m.sqrt(r*(2-r)/(1-r*r)); k=(1+r)/(2-r)
    return r,q,k,(1-r)/r,2*alpha*rp/(2-rp),2*alpha*r/(2-r)
for alpha,Q in [(3,m.mpf('.2')),(3,m.mpf('1')),(5,m.mpf('.1')),(8,m.mpf('.8'))]:
    r,q,k,om0,vp,vm=data(alpha,Q)
    H=(1-q*k)/(1+q*k)
    th=lambda n,u:m.jtheta(n,m.pi*u,q)
    L=lambda n,u:m.pi*m.jtheta(n,m.pi*u,q,1)/th(n,u)
    f=lambda u:L(3,u)-L(2,u)
    weights=m.nsum(lambda n:(-1)**(n-1)*(q**n*k**n+om0**(-n))/(1+q**n),[1,m.inf])
    assert abs(H-(1-2*weights))<m.mpf('1e-39')
    for c in (m.mpf('1.08'),m.mpf('1.3')):
        R=c*m.sqrt(Q)
        def integrand(theta):
            v=R*m.exp(1j*theta); w=k*(v-vp)/(v-vm)
            assert 1<abs(w)<1/q
            return f(m.log(w)/(2*m.pi*1j))
        mean=m.quad(integrand,[0,m.pi/2,m.pi,3*m.pi/2,2*m.pi])/(2*m.pi)
        assert abs(mean+m.pi*1j*H)<m.mpf('1e-35')
    eta=q**(m.mpf(1)/12)*m.qp(q*q,q*q)
    a=th(2,0)**2*th(3,0)**2
    assert abs(a/(eta**6*th(4,0)**2)-4/th(4,0)**4)<m.mpf('1e-35')
    # Actual ND bosonic trace: four real half-integer oscillators.
    znd=q**(m.mpf(1)/6)/m.qp(q,q*q)**4
    assert abs(znd-(eta/th(4,0))**2)<m.mpf('1e-38')
    print('local contour',alpha,Q,m.nstr(H,20))

m.mp.dps=60
def R(q):return q*q/(1+m.sqrt(1-q*q+q**4))
def G(q):
    r=R(q); k=(1+r)/(2-r)
    return (1-q*k)/(1+q*k)/m.jtheta(4,0,q)**4
def finite(alpha):
    q0=data(alpha,m.mpf(1))[1]
    f=m.log(alpha*q0)+m.quad(lambda q:(G(q)-1)/q if q else m.mpf(7),[0,q0/2,q0])
    return f,q0
for alpha in (3,5,8,20,50,1000):
    f,q0=finite(alpha)
    # Independent Q-space integral at large finite T, directly subtract the retained term.
    TT=m.mpf(70)
    f2=m.quad(lambda L: G(data(alpha,m.exp(-L))[1])*
                      (-m.diff(lambda x:m.log(data(alpha,m.exp(-x))[1]),L))-m.mpf('0.5'),
                [0,1,3,8,20,40,TT])
    assert abs(f2-f)<m.mpf('1e-12')
    s0=m.mpf(4*alpha*alpha)
    v=s0/(s0*s0-1)+m.log1p(-1/s0)/8
    print('finite',alpha,m.nstr(q0,15),m.nstr(f,24),'raw joined',m.nstr(f/2-2*v,24))
assert abs(1000*finite(1000)[0]-7)<m.mpf('.03')
# Retained cubic contractions, independent real Gaussian.
kap,C,D,u=S.symbols('kappa C D u',nonzero=True)
P=-2/C
sep=-kap**2*P*2*D*u; bub=-kap**2*P*D*u
assert S.simplify(sep.subs(kap,S.Rational(1,4))-D*u/(4*C))==0
assert S.simplify(bub.subs(kap,S.Rational(1,4))-D*u/(8*C))==0
assert S.simplify((sep+bub).subs(kap,S.Rational(1,4))-3*D*u/(8*C))==0
print("B.1 Schottky, weighted X0, mixed oscillator, Q-cut finite remainder and retained split passed.")
