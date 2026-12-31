import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from math import pi
rng=np.random.default_rng(330)
sig=[np.eye(2),-1j*np.array([[0,1],[1,0]]),-1j*np.array([[0,-1j],[1j,0]]),-1j*np.diag([1,-1])]
h=.8
H=np.array([[h,0,0,h]],complex)
def delta(H,Phi,x):
    return np.vstack((H,sum(np.kron(P-xi*np.eye(len(P)),S) for P,xi,S in zip(Phi,x,sig))))
def phi(d):return [np.diag([-d/2,d/2]),np.zeros((2,2)),np.zeros((2,2)),np.zeros((2,2))]
def exact_evals(d,x):
    t1=np.sum((x+np.array([d/2,0,0,0]))**2)
    t2=np.sum((x-np.array([d/2,0,0,0]))**2)
    l=(t1+t2)/2+h*h
    s=np.sqrt(h**4+d*d*x[0]**2)
    return sorted([t1,t2,l-s,l+s])
for d in (0,.001,.1,1.,3.):
    for x in (np.array([-d/2,0,0,0]),*rng.normal(size=(20,4))):
        D=delta(H,phi(d),x)
        assert np.allclose(eigh(D.conj().T@D,eigvals_only=True),exact_evals(d,x),atol=1e-12)
# Coefficient spinor rows span all sites, so H fixed forces G=I.
assert np.linalg.matrix_rank(H.reshape(2,2).T)==2
D0=delta(H,phi(.7),np.array([-.35,0,0,0]))
s0=np.linalg.svd(D0,compute_uv=False)
gamma=s0[-2]; threshold=gamma/2
def projector(D,squared=False):
    M=D.conj().T@D if squared else D@D.conj().T
    lam,U=eigh(M)
    Q=U[:,lam<threshold**2]
    return Q@Q.conj().T
PL0,PR0=projector(D0),projector(D0,True)
_,VL=eigh(PL0);_,VR=eigh(PR0)
# Sort reference low bases first.
VL=VL[:,::-1];VR=VR[:,::-1]
def direct(P,P0):
    I=np.eye(len(P))
    X=P@P0+(I-P)@(I-P0)
    M=I-(P-P0)@(P-P0)
    l,W=eigh(M)
    return X@W@np.diag(l**-.5)@W.conj().T
for j in range(100):
    dP=[]
    for P in phi(.7):
        Z=rng.normal(size=P.shape)+1j*rng.normal(size=P.shape)
        dP.append((Z+Z.conj().T)/2*.003)
    HH=H+.003*(rng.normal(size=H.shape)+1j*rng.normal(size=H.shape))
    DD=delta(HH,[A+B for A,B in zip(phi(.7),dP)],np.array([-.35,0,0,0])+rng.normal(size=4)*.003)
    eps=np.linalg.norm(DD-D0,2); assert eps<gamma/4
    PL,PR=projector(DD),projector(DD,True)
    UL,UR=direct(PL,PL0),direct(PR,PR0)
    assert np.allclose(UL.conj().T@UL,np.eye(5)) and np.allclose(UR.conj().T@UR,np.eye(4))
    S=VL.conj().T@UL.conj().T@DD@UR@VR
    assert np.linalg.norm(S[:2,1:])+np.linalg.norm(S[2:,:1])<1e-10
    assert np.linalg.norm(S[:2,:1],2)<=eps+1e-10
    A=S[2:,1:]; assert min(np.linalg.svd(A,compute_uv=False))>=gamma-eps-1e-10
    ratio=np.linalg.det(A.conj().T@A).real/np.prod(s0[:3]**2)
    assert (1-eps/gamma)**6<=ratio<=(1+eps/gamma)**6
print('100 random spectral block tests; spectrum and free stabiliser verified')
def integral(u,c,a=1.):
    def exponent(y,sign):
        # stable rationalised sqrt difference
        correction=(c*c*y*y/u**2)/(np.sqrt(h**4+c*c*y*y/u**4)+h*h)
        return y*y+c*c/4+((2*h*h*u*u+correction) if sign>0 else -correction)
    other=quad(lambda y: np.exp(-a*exponent(y,-1))+np.exp(-a*exponent(y,1)),-np.inf,np.inf,epsabs=1e-12)[0]*(pi/a)**1.5
    return 2+other/(pi/a)**2
for c in (0,.5,2,4,8):
    expected=2+np.exp(-c*c/4)
    vals=[integral(u,c) for u in (20,80,320)]
    print(f'c={c}:', vals, 'limit', expected)
    assert abs(vals[-1]-expected)<1e-5
# Coalesced exact kernel polarisation. Check direct differentiations
# of V against a=beta b·omega and f from projector identities.
tau=[1j*S for S in sig[1:]]
def full_kernel(x,w,L):
    r=np.linalg.norm(x); n=x/r
    Q=sum(ni*S for ni,S in zip(n,sig))
    V=np.r_[r, L*np.kron(np.eye(len(w)//2),Q)@w]/np.sqrt(r*r+L*L)
    return V
def analytic_a_f(x,w,L):
    r2=x@x
    r=np.sqrt(r2); n=x/r
    W=w.reshape(-1,2)
    rho=W.T@W.conj()
    b=np.array([np.trace(rho@S).real for S in tau])
    Q=sum(ni*S for ni,S in zip(n,sig))
    dn=(np.eye(4)-np.outer(n,n))/r
    om=np.zeros((3,4))
    for j in range(4):
        dQ=sum(nij*S for nij,S in zip(dn[:,j],sig))
        om[:,j]=[(np.trace(S.conj().T@Q.conj().T@dQ)/2).real for S in sig[1:]]
    beta=L*L/(r2+L*L)
    dbeta=-2*L*L*x/(r2+L*L)**2
    bo=b@om
    f=np.outer(dbeta,bo)-np.outer(bo,dbeta)
    for k,i,j in [(0,1,2),(1,2,0),(2,0,1)]:
        f-=2*beta*b[k]*(np.outer(om[i],om[j])-np.outer(om[j],om[i]))
    return beta*bo, f, b
def numerical_a_f(x,w,L):
    e=1e-5
    V=full_kernel(x,w,L)
    dV=np.array([(full_kernel(x+e*E,w,L)-full_kernel(x-e*E,w,L))/(2*e) for E in np.eye(4)]).T
    a=(1j*V.conj()@dV).real
    G=dV.conj().T@dV
    f=(1j*(G-G.T)).real
    return a,f
L=np.sqrt(2)*h
for b3 in (0.,.2,.6,1.):
    w=np.array([np.sqrt((1+b3)/2),0,0,np.sqrt((1-b3)/2)])
    for x in rng.normal(size=(30,4)):
        a,f,b=analytic_a_f(x,w,L)
        an,fn=numerical_a_f(x,w,L)
        assert np.allclose(a,an,atol=1e-8) and np.allclose(f,fn,atol=1e-8)
        assert np.allclose(b,[0,0,b3])
        assert np.linalg.norm(delta((L*w.conj())[None,:],phi(0),x).conj().T@full_kernel(x,w,L))<1e-10
    def radial(r):
        beta=L*L/(r*r+L*L); dbeta=-2*L*L*r/(r*r+L*L)**2
        return -b3*b3*beta*dbeta
    integrated=quad(radial,0,np.inf,epsabs=1e-11)[0]
    assert abs(integrated-b3*b3/2)<1e-9
    print(f'Bloch z={b3}, integrated bulk ch2={integrated:.10f}')
print('All Berry checks passed')
