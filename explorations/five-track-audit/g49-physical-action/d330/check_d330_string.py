"""D330: finite-dimensional CP and square-Clifford BSFT diagnostic checks."""
from fractions import Fraction
import numpy as np
from scipy.linalg import expm
import mpmath as mp
mp.mp.dps=50
def logR(y):
    return mp.loggamma(y+1)-mp.log(y)/2-mp.loggamma(y+mp.mpf('.5'))
for y in map(mp.mpf,['0.01','0.1','1','3','10','100','100000']):
    exact=logR(y)
    integ=mp.quad(lambda t:mp.exp(-y*t)*mp.tanh(t/4)/(2*t),[0,mp.inf])
    assert abs(exact-integ)<mp.mpf('1e-35')
    assert 1/(8*y)-1/(192*y**3)<exact<1/(8*y)
    print('square slope',mp.nstr(y,8),'logR',mp.nstr(exact,12))
# Fixed singular values; compare orientation under complex structure.
s=np.diag([1.,2.,3.,4.])
J=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
P=np.eye(4)[[0,2,1,3]]
def bracket(A):
    G=A.T@A
    Om=A.T@J@A
    return np.trace(G)**2-np.trace(G@G)-np.sum(Om**2)
assert abs(bracket(s)-250)<1e-9 and abs(bracket(P@s)-400)<1e-9
rng=np.random.default_rng(330)
# Finite Gaussian Wick check, using s=t=1, cross=c. Test exact trace.
c=.25
n=500000
X=rng.normal(size=(n,4))
Y=c*X+np.sqrt(1-c*c)*rng.normal(size=(n,4))
for A in [s,P@s]:
    V=X@A.T; W=Y@A.T
    V=V[:,::2]+1j*V[:,1::2]; W=W[:,::2]+1j*W[:,1::2]
    diff=-np.abs(V[:,0]*W[:,1]-V[:,1]*W[:,0])**2
    target=-(1-c*c)*bracket(A)
    se=diff.std(ddof=1)/np.sqrt(n)
    print('bosonic Gaussian mixing sample',diff.mean(),'target',target,'se',se)
    assert abs(diff.mean()-target)<5*se
# Constant and two-segment exact bosonic CP traces.
for _ in range(40):
    n1=rng.normal(size=2)+1j*rng.normal(size=2); n1/=np.linalg.norm(n1)
    n2=rng.normal(size=2)+1j*rng.normal(size=2); n2/=np.linalg.norm(n2)
    a,b=rng.random(2)*4
    r1,r2=np.exp(-a),np.exp(-b)
    exact=np.trace(expm(-a*np.outer(n1,n1.conj()))@expm(-b*np.outer(n2,n2.conj())))+r1*r2
    error=-(1-r1)*(1-r2)*(1-abs(np.vdot(n1,n2))**2)
    assert abs(exact-(1+2*r1*r2)-error)<1e-12
# Gauge metric and scaled-core invariance.
for _ in range(20):
    A=rng.normal(size=(4,4)); y=rng.normal(size=4)
    C=A[::2,:]+1j*A[1::2,:]
    v=C@y; norm=np.linalg.norm(v); n=v/norm; V=np.array([-n[1].conj(),n[0].conj()])
    b=V.conj()@C/norm
    sig=np.linalg.svd(A,compute_uv=False)
    value=np.sum(abs(b)**2)
    assert 2*sig[-1]**2/norm**2-1e-12<=value<=2*sig[0]**2/norm**2+1e-12
    for u in [1,10,10000]:
        x=y/u; vx=C@x; nx=vx/np.linalg.norm(vx); Vx=np.array([-nx[1].conj(),nx[0].conj()])
        bx=Vx.conj()@C/np.linalg.norm(vx)
        assert np.allclose(bx/u,b)
# Fixed circular trajectory check independent numerical integration.
from scipy.integrate import solve_ivp
for a in [0.1,1,6,20,100]:
    def rhs(t,flatten):
        v=np.array([np.cos(2*np.pi*t),np.sin(2*np.pi*t)])
        return (-a*np.outer(v,v)@flatten.reshape(2,2)).ravel()
    U=solve_ivp(rhs,(0,1),np.eye(2).ravel(),rtol=1e-10,atol=1e-12).y[:,-1].reshape(2,2)
    z=mp.mpf(str(a)); k=mp.sqrt(z*z/4-4*mp.pi**2)
    exact=2*mp.exp(-z/2)*mp.cosh(k)
    assert abs(np.trace(U)-complex(exact))<1e-8
print('all finite CP, gauge metric and square-slope checks passed')
# Stabilised homotopy: exact two singular values, including endpoint.
for _ in range(24):
    A=rng.normal(size=(4,4)); x=rng.normal(size=4); v0=A@x
    v=v0[::2]+1j*v0[1::2]; w=np.array([-v[1].conj(),v[0].conj()])
    u=17.; mass=1.4
    r2=np.vdot(v,v).real
    for theta in [0.,.3,1.2,np.pi/2]:
        T=u*np.vstack([np.column_stack([v,np.sin(theta)*w]),[0,mass*np.cos(theta)]])
        target=u*u*np.diag([r2,np.sin(theta)**2*r2+mass**2*np.cos(theta)**2])
        assert np.allclose(T.conj().T@T,target,atol=1e-10)
# Actual Gaussian second mode integration, rescale y=u A x, factor in coordinates.
from scipy.integrate import quad
A=np.diag([.4,.7,1.2,1.7]); a=.9; mass=1.4
for c0 in [0.,.2,1.2,4.]:
    for u in [20.,100.]:
        theta=np.arccos(c0/u)
        j=quad(lambda y: np.exp(-a*np.sin(theta)**2*y*y),-np.inf,np.inf)[0]
        numeric=j**4*np.exp(-a*mass**2*c0*c0)/abs(np.linalg.det(A))
        exact=np.pi**2*np.exp(-a*mass**2*c0*c0)/(a*a*abs(np.linalg.det(A))*np.sin(theta)**4)
        assert abs(numeric/exact-1)<1e-11
print('stabilised 3x2 singular values and endpoint Gaussian crossover checks passed')
