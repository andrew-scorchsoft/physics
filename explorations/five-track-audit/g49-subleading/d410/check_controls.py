"""D410 independent numerical controls: compact heat kernels, radial rechart."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma

def theta(nu,beta):
    # choose the rapidly converging direct or Poisson representation
    if nu>=1:
        n=np.arange(-max(20,int(10/math.sqrt(nu))),max(20,int(10/math.sqrt(nu)))+1)
        return np.sum(np.exp(-nu*(n+beta)**2))
    n=np.arange(1, max(20,int(10*math.sqrt(nu)))+1)
    return math.sqrt(math.pi/nu)*(1+2*np.sum(np.exp(-math.pi**2*n*n/nu)*np.cos(2*math.pi*n*beta)))
for R in [1,2,10,100]:
    for t in [0.01,1.,10.,1000.]:
        for beta in [0,.2,.5,.9]:
            K=theta(t/R**2,beta)/(2*math.pi*R)
            bound=(4*math.pi*t)**(-.5)+1/(2*math.pi*R)
            assert K<=bound+1e-12
            assert K<=theta(t/R**2,0)/(2*math.pi*R)+1e-12
    print('R, ratio at shifted beta .37, t=10:',R, theta(10/R**2,.37)/(2*math.pi*R)*(4*math.pi*10)**.5)
for c in range(1,6):
    d=10-c; R=1.0; S=10.
    # product bound expanded binomially, integrate two-tube s-weighted kernel
    bound=sum(math.comb(c,j)*(4*math.pi)**(-(10-j)/2)*(2*math.pi*R)**(-j)*S**(2-(10-j)/2)/((10-j)/2-2) for j in range(c+1))
    actual=quad(lambda t: t*(4*math.pi*t)**(-d/2)*(theta(t/R**2,0)/(2*math.pi*R))**c,S,np.inf,epsabs=1e-18)[0]
    assert actual<=bound+1e-15
    print('compact dims, two-tube tail, upper bound:',c,actual,bound)
# independent exact Gamma(3,W) radial integrals:
for W in [.3,1.,2.,10.]:
    for B in [0.,.5,4.,100.]:
        def integral(f): return quad(lambda h: (W**3/2)*h*h*math.exp(-(W+B)*h)*f(h),0,np.inf,epsabs=1e-12)[0]
        direct=integral(lambda h:4*h-W*h*h)
        required=B*integral(lambda h:h*h)
        assert abs(direct-required)<1e-11
        assert abs(required-12*B*W**3/(W+B)**5)<1e-11
# dimensionless marginal residual at joint cutoff:
for t in [.001,.1,.5,1.,2.,10.,100.]:
    ratio=12*t*quad(lambda s:2/gamma(3.5)*s**9*math.exp(-s*s)/(s+t)**5,0,np.inf,epsabs=1e-12)[0]
    assert ratio>0
    print('t, fake half-order/epsilon:',t,ratio)
print('PASS')
from scipy.linalg import expm
# Compression of oscillator displacement differs from exponentiation of compressed generator.
beta=.35+.2j
for N in range(1,8):
    A=np.diag(np.sqrt(np.arange(1,N+1)),1)
    small=expm(beta*A.T-np.conj(beta)*A)
    compressed=math.exp(-abs(beta)**2/2)*expm(beta*A.T)@expm(-np.conj(beta)*A)
    assert abs(np.linalg.det(small)-1)<1e-12
    assert abs(np.linalg.det(compressed)-math.exp(-(N+1)*abs(beta)**2/2))<1e-12
    print('oscillator levels, compressed det',N+1,np.linalg.det(compressed).real)
# finite volume correction integrated heat kernels for one compact dimension, alpha=1
from scipy.special import zeta
for R in [1.,2.,4.]:
    for m in [0,1]:
        # m=0 single tube; m=1 integrated two-tube measure s ds
        exact=2*(4*math.pi)**-5*gamma(4-m)*math.pi**(-2*(4-m))*zeta(8-2*m)*R**(-2*(4-m))
        def excess(t):
            if t<1:
                return 2*sum(math.exp(-math.pi**2*l*l/t) for l in range(1,21))
            return theta(t,0)*math.sqrt(t/math.pi)-1
        # rescale before integrating; never subtract nearly equal Poisson sums at short time.
        actual=(4*math.pi)**-5*R**(-2*(4-m))*quad(lambda t:t**(m-5)*excess(t),0,np.inf,epsabs=1e-13)[0]
        assert abs(actual-exact)<max(1e-25,1e-5*exact)
        print('finite volume R,m,exact',R,m,exact)
print('PASS oscillator-regulator and compact defect bounds')
# Exact QME density-current toy: divergence-free full flow, nonzero frozen-source mark.
from scipy.special import iv
for g in [.01,.07,.2]:
    direct=quad(lambda x:math.cos(x)*math.exp(-3*g*math.cos(x)),0,2*math.pi,epsabs=1e-12)[0]
    assert abs(direct+2*math.pi*iv(1,3*g))<1e-12
    print('QME toy g, frozen source coefficient',g,direct)
# Gaussian source transport identity, including truncated propagator residue.
K=1.7; g=.1; alpha=.3; kappa=.4; c=.8; d=.6
W=lambda j: alpha*j+g*kappa*j*j/2
w=lambda j: c+g*d*j
Wp=lambda j:alpha+g*kappa*j
for T in [1.,3.,10.,math.inf]:
    P=(1-math.exp(-T*K))/K
    rho=lambda j:math.exp(-j*j/(2*P)+W(j))/math.sqrt(2*math.pi*P)
    dd=quad(lambda j:rho(j)*(g*d+w(j)*Wp(j)),-np.inf,np.inf,epsabs=1e-12)[0]
    lhs=quad(lambda j:rho(j)*(g*d+w(j)*Wp(j)-K*j*w(j)),-np.inf,np.inf,epsabs=1e-12)[0]
    assert abs(lhs-math.exp(-T*K)*dd)<1e-12
    print('sewing T, transport residual',T,lhs)
print('PASS QME frozen-source and Gaussian sewing controls')
# Sharp relative-separation seam in the SWY leading density. Verify independent integration.
for c0 in [1.,2.,3.]:
    qedge=c0**4/gamma(3.5)*quad(lambda s:s**9*math.exp(-s*s-c0*s),0,np.inf,epsabs=1e-12)[0]
    avg=quad(lambda s:2/gamma(3.5)*s**6*math.exp(-s*s)*(s**3/2)*c0**4*math.exp(-s*c0),0,np.inf,epsabs=1e-12)[0]
    assert abs(qedge-avg)<1e-12
    print('sharp c, omitted seam / epsilon',c0,qedge)
A,B,aa,b=2,3,5,7
E1,E2,E3=A,A*A+1,A*A*A+3*A
terms=[b*A*E1,aa*B*E1,-b*E2,b,aa*B*(A*E2-E3)/2]
assert sum(terms)==0
print('PASS sharp seam and exact source transport',terms)
