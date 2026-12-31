"""D373 finite compact BCC gluing and internal fermionic chiral block.
Numerical tests of finite Gaussian form and exact theta identity, not a
decorated annulus or a renormalized full determinant.
"""
import numpy as np
from scipy.linalg import eigh
import mpmath as mp
mp.mp.dps=50

def funcs(t,T):
    q=mp.exp(-mp.pi*T)
    return [None]+[lambda v,i=i:mp.jtheta(i,mp.pi*v,q) for i in range(1,5)]
def raw(T,z,J):
    th=funcs(z,T)
    # For one active orientation, descendant shifts one q by -1.
    x=(-mp.mpf('.5')+J)*z
    y=(-mp.mpf('.5')-J)*z
    return th[3](x)*th[3](y)*th[3](0)**2-th[4](x)*th[4](y)*th[4](0)**2-th[2](x)*th[2](y)*th[2](0)**2
for T,zf in ((mp.mpf('.71'),mp.mpf('.33')),(mp.mpf('1.2'),mp.mpf('.38')),(mp.mpf('2.4'),mp.mpf('.43'))):
    z=1j*T*zf
    th=funcs(z,T)
    for J in (mp.mpf('0'),mp.mpf('.07'),mp.mpf('-.13')):
        predicted=2*th[1](z/2)**2*th[1](J*z)**2
        assert abs(raw(T,z,J)-predicted)<mp.mpf('1e-42'),(T,J,raw(T,z,J),predicted)
    step=mp.mpf('1e-10')
    # z/2 and Jz fixed by Riemann transformed arguments.
    coef=2*th[1](z/2)**2*z*z*mp.diff(th[1],0)**2
    assert abs((raw(T,z,step)+raw(T,z,-step))/2/step**2-coef)/abs(coef)<mp.mpf('1e-17')
    print("T, y/T, coefficient J²:",T,zf,mp.nstr(coef,12))
# Unexcited prime spin factor's normalized derivative is z-dependent.
T=mp.mpf('1.2')
th=funcs(0,T)
for frac in (mp.mpf('.2'),mp.mpf('.4')):
    z=1j*T*frac
    E=th[1](z)/mp.diff(th[1],0)
    dlocal=2*z*mp.diff(th[3],z/2)/th[3](z/2)-2*mp.log(E/z)
    print("theta3 normalized primary-pair angle slope at",frac,":",mp.nstr(dlocal,12))

# Finite Fourier Galerkin model using actual continuum Dirichlet-to-Neumann
# symbol restricted to a compact Neumann subspace; test Stokes bound
# with smooth, compactly supported real boundary functions.
# Spectator C=A corresponds far Dirichlet; C=B has arbitrary far fields.
L=0.7; N=512
y=np.arange(N)/N
freq=2*np.pi*np.fft.fftfreq(N,d=1/N)
k=np.abs(freq); ksafe=k.copy();ksafe[0]=1
a=k/np.tanh(L*ksafe); a[0]=1/L
bb=-k/np.sinh(np.minimum(L*ksafe,350)); bb[0]=-1/L
def apply_sym(sym,mat):
    return np.fft.ifft(sym[:,None]*np.fft.fft(mat,axis=0),axis=0).real
def build(m,C):
    # choose smooth supported basis on outer B-interval to enforce DD elsewhere
    u=(y-.2)/.59
    mask=(u>0)&(u<1)
    v=np.zeros_like(u);v[mask]=np.exp(-.07/(u[mask]*(1-u[mask])))
    X=np.stack([v*np.sin(np.pi*j*u) for j in range(1,m+1)],axis=1)
    X,_=np.linalg.qr(X)
    if C=="A":
        K=X.T@apply_sym(a,X)
        D=X.T@apply_sym(1j*freq,X)
    else:
        # Far B spectator: arbitrary periodic fields including Neumann zero
        # modes, whose relative constant is controlled by the DD arc.
        Y=np.stack([np.ones_like(y)]+[f(2*np.pi*j*y) for j in range(1,m+1) for f in (np.sin,np.cos)],axis=1)
        Y,_=np.linalg.qr(Y)
        ab=X.T@apply_sym(bb,Y)
        K=np.block([[X.T@apply_sym(a,X),ab],[ab.T,Y.T@apply_sym(a,Y)]])
        D=np.block([[X.T@apply_sym(1j*freq,X),np.zeros((m,2*m+1))],
                   [np.zeros((2*m+1,m)),-Y.T@apply_sym(1j*freq,Y)]])
    D=(D-D.T)/2
    lam,U=eigh((K+K.T)/2)
    assert lam[0]>0
    sq=(U/np.sqrt(lam))@U.T
    A=sq@D@sq
    sv=np.linalg.svd(A,compute_uv=False)
    assert sv[0]<=1+1e-10
    # Two real target coordinates, constant B is imaginary Euclidean form
    M=1j*np.kron(np.array([[0,1],[-1,0]]),A)
    def rat(b):return np.linalg.det(np.eye(M.shape[0])+b*M)**(-.5)
    assert abs(rat(.24)-rat(-.24))<1e-11
    # ln ratio = (b²/4) tr M² + O(b4)
    coef=np.trace(M@M).real/4
    assert coef<=1e-12
    bsmall=1e-3
    numerical=np.log(rat(bsmall)).real/bsmall**2
    assert abs(numerical-coef)<1e-5*(1+abs(coef))
    print("C",C,"m",m,"max normalized flux-form norm",sv[0],"finite-mode J²-logdet coefficient in b",coef)
for C in ("A","B"):
    for m in (4,8,12):build(m,C)
