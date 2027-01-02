"""D455 independent finite-angle folded strip geometry checks."""
import numpy as np
from math import atan, pi, sin, sqrt, log
from numpy.polynomial.legendre import leggauss

# SU(2) matrices; vector representation is two copies, with real structure.
sigma=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
I=np.eye(2,dtype=complex)
def dot(v): return np.tensordot(v,sigma,axes=1)
def W(f,x):
    r=np.linalg.norm(f)
    if r == 0: return I.copy()
    t=atan(r)/pi
    return np.cos(t*x)*I+1j*np.sin(t*x)*dot(f/r)
def dW(f,x,i):
    r=np.linalg.norm(f); n=f/r; t=atan(r)/pi; dt=n[i]/(pi*(1+r*r)); dn=(np.eye(3)[i]-n*n[i])/r
    return -x*np.sin(t*x)*dt*I+1j*x*np.cos(t*x)*dt*dot(n)+1j*np.sin(t*x)*dot(dn)
def dM(f,i):
    r=np.linalg.norm(f); n=f/r; t=atan(r)/pi
    return dot(n)*n[i]/(pi*(1+r*r))+dot(np.eye(3)[i]-n*n[i])*t/r
nodes,weights=leggauss(32)
rng=np.random.default_rng(455)
for _ in range(30):
    f=rng.normal(size=3)*10**rng.uniform(-2,2); r=np.linalg.norm(f); n=f/r; t=atan(r)/pi
    M=t*dot(n)
    for i in range(3):
        # Integrate exact matrix-valued derivatives of the normalized frame.
        A=sum(w*(W(f,x*pi).conj().T@dW(f,x*pi,i)) for x,w in zip(nodes,weights))/2
        candidate=1j*(1-sin(2*pi*t)/(2*pi*t))/(2*r)*dot(np.cross(n,np.eye(3)[i]))
        assert np.max(abs(A-candidate))<2e-13
        B=-1j/(2*pi)*(W(f,pi).conj().T@dW(f,pi,i)-W(f,-pi).conj().T@dW(f,-pi,i))
        C=dM(f,i)+A@M-M@A
        assert np.max(abs(B-C))<5e-14
        assert np.max(abs(B-sigma[i]/(pi*(1+r*r))))<5e-14
print('90 arbitrary-direction integrated connection and endpoint-current checks pass')

# Real quaternionic vector representation and explicit Clifford lift.
E=np.array([[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]],[[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]],[[0,0,0,-1],[0,0,-1,0],[0,1,0,0],[1,0,0,0]]],dtype=int)
# E_i are left quaternion multiplication, reflected to match ASD orientation.
O=np.diag([-1,1,1,1]); E=np.array([O@e@O for e in E])
assert E[0,0,1]==1 and E[0,2,3]==-1
# S_i=i E_i gives Pauli multiplication.
S=1j*E
for i in range(3):
    assert np.array_equal(E[i].T,-E[i])
    j=(i+1)%3;k=(i+2)%3
    assert np.array_equal(E[i]@E[j],E[k])
    assert np.array_equal(S[i]@S[j],1j*S[k])
gamma=np.array([np.kron(sigma[0],I),np.kron(sigma[1],I),np.kron(sigma[2],sigma[0]),np.kron(sigma[2],sigma[1])])
for i in range(4):
    for j in range(4):
        assert np.array_equal(gamma[i]@gamma[j]+gamma[j]@gamma[i],2*np.eye(4)*(i==j))
lift=lambda A: sum(A[a,b]*gamma[a]@gamma[b] for a in range(4) for b in range(4))/4
L=np.array([lift(1j*s) for s in S])
G=gamma[0]@gamma[1]@gamma[2]@gamma[3]
assert np.array_equal(-L[0]@L[0],(np.eye(4)+G)/2)
for i in range(3):
    for c in range(4):
        assert np.array_equal(L[i]@gamma[c]-gamma[c]@L[i],sum((1j*S[i])[a,c]*gamma[a] for a in range(4)))
    assert np.allclose(np.linalg.eigvalsh(-1j*L[i]),[-1,0,0,1])
    j=(i+1)%3;k=(i+2)%3
    assert np.array_equal(L[i]@L[j]-L[j]@L[i],-2*L[k])
print('Exact quaternion/Clifford commutation and light chirality weights pass')

# Actual symmetric cutoff cross signs n,m=1,...,N; l=n+m.
# HS square for a single eigenvalue mu under Fourier multiplication W=e^{i mu x}.
def hs2(mu,N):
    l=np.arange(2,2*N+1,dtype=float)
    count=np.minimum(l-1,2*N-l+1)
    return (sin(pi*mu)/pi)**2*np.sum(count/(mu-l)**2)
for mu in [-.45,-.2,.1,.4]:
    N=20000
    ratio=(hs2(mu,2*N)-hs2(mu,N))/log(2)
    assert abs(ratio-(sin(pi*mu)/pi)**2)<2e-5
print('Fourier cross-polarization HS logarithmic coefficient checks pass')

# Direct curvature at f=0 from frame derivatives ∂iW(0)=i x σ_i/π.
for i in range(3):
    j=(i+1)%3; k=(i+2)%3
    F=sum(w*x*x*(sigma[i]@sigma[j]-sigma[j]@sigma[i]) for x,w in zip(nodes,weights))/2
    assert np.max(abs(F-2j*sigma[k]/3))<2e-15
print('Origin curvature from independent projector formula passes')

# Noncommuting skew F and dF: independent positive-square-root endpoint
# derivative, divided difference of arctan(iF), and integrated Frechet exp.
from scipy.linalg import expm_frechet, solve_sylvester
for dim in (4,6):
    for _ in range(20):
        X=rng.normal(size=(dim,dim)); F=(X-X.T)*10**rng.uniform(-1,1)
        X=rng.normal(size=(dim,dim)); dF=X-X.T
        eye=np.eye(dim)
        G=eye-F@F; vals,V=np.linalg.eigh(G)
        Q=(V*np.sqrt(vals))@V.T; Qinv=(V/np.sqrt(vals))@V.T
        dQ=solve_sylvester(Q,Q,-(F@dF+dF@F)); dQinv=-Qinv@dQ@Qinv
        Wp=(eye-F)@Qinv; Wm=(eye+F)@Qinv
        dWp=-dF@Qinv+(eye-F)@dQinv; dWm=dF@Qinv+(eye+F)@dQinv
        assert np.max(abs((Wp+Wm)/2-Qinv))<2e-14
        B=-1j/(2*pi)*(Wp.T@dWp-Wm.T@dWm)
        target=1j/pi*Qinv@dF@Qinv
        assert np.max(abs(B-target))<2e-12
        vals,U=np.linalg.eigh(1j*F); fun=np.arctan(vals)/pi; M=(U*fun)@U.conj().T
        assert max(abs(vals))>0 and np.max(abs(fun))<.5
        diff=vals[:,None]-vals[None,:]; dd=np.empty_like(diff)
        near=abs(diff)<1e-10
        np.divide(fun[:,None]-fun[None,:],diff,where=~near,out=dd)
        dd[near]=np.broadcast_to((1/(pi*(1+vals**2)))[:,None],dd.shape)[near]
        dM=U@(dd*(U.conj().T@(1j*dF)@U))@U.conj().T
        A=np.zeros_like(M)
        for x,w in zip(nodes,weights):
            W,dW_=expm_frechet(1j*pi*x*M,1j*pi*x*dM)
            A+=w/2*(W.conj().T@dW_)
        assert np.max(abs(dM+A@M-M@A-target))<2e-12
print('40 general noncommuting skew-F boundary/Cayley and integrated FH checks pass')
