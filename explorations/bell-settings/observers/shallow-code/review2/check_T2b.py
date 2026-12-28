"""T2 of SHALLOW.md for one spin j (refined).  Same test as check_T2.py but with a Gaussian
ghat (integration by parts only needs rapid decay) so both sides are accurate on the grid,
and with JJ in closed form (Rodrigues), its sign fixed against the trace definition.
Compares int dc tau(|D_{a1}..D_{ap} N_c|^2) (direct, c-grid) with (2pi)^3 int tau(|Phi_p|^2)
(the map of T2), p = 0,1,2,3."""
import numpy as np
from scipy.linalg import expm
j = 1.5; d = int(2*j+1)
m = j - np.arange(d)
Jp = np.zeros((d,d))
for k in range(1,d):
    mm = m[k]; Jp[k-1,k] = np.sqrt((j-mm)*(j+mm+1))
J = [ (Jp+Jp.T)/2, (Jp-Jp.T)/(2j), np.diag(m).astype(complex) ]
tau = lambda X: np.trace(X).real/d
sig = 0.25; h = 0.04; L = 64
g1 = (np.arange(L)-L//2)*h
E = np.meshgrid(g1, g1, g1, indexing='ij')
r2 = sum(e**2 for e in E)
ghat = np.exp(-r2/(2*sig**2)); ghat /= np.sqrt((ghat**2).sum()*h**3*(2*np.pi)**3)
def cross(v):
    return np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
def Rtrace(eta,u):
    U = expm(1j*u*sum(e*Jc for e,Jc in zip(eta,J))); t=tau(J[0]@J[0])
    return np.array([[tau(U@J[a]@U.conj().T@J[b])/t for b in range(3)] for a in range(3)])
def Rrod(eta,u,s):
    th = np.linalg.norm(eta); K = cross(s*eta/th); ph=u*th
    return np.eye(3)+np.sin(ph)*K+(1-np.cos(ph))*K@K
eta0 = np.array([0.3,-0.5,0.2])
s = min([1,-1], key=lambda s: np.abs(Rtrace(eta0,0.7)-Rrod(eta0,0.7,s)).max())
print("Rodrigues sign", s, "error", np.abs(Rtrace(eta0,0.7)-Rrod(eta0,0.7,s)).max())
# JJ field in closed form
th = np.sqrt(r2); ths = np.where(th>0, th, 1)
n = [s*e/ths for e in E]
K = np.zeros(E[0].shape+(3,3))
K[...,0,1]=-n[2]; K[...,0,2]=n[1]; K[...,1,0]=n[2]; K[...,1,2]=-n[0]; K[...,2,0]=-n[1]; K[...,2,1]=n[0]
c1 = np.where(th>1e-12, (1-np.cos(th))/ths, 0.0)
c2 = np.where(th>1e-12, 1-np.sin(th)/ths, 0.0)
JJ = np.eye(3) + c1[...,None,None]*K + c2[...,None,None]*np.einsum('...ij,...jk->...ik',K,K)
# check against numerical integral at one point
gl_u, gl_w = np.polynomial.legendre.leggauss(16); gl_u=(gl_u+1)/2; gl_w=gl_w/2
i0 = (L//2+5, L//2-3, L//2+7); et = np.array([g1[i] for i in i0])
print("JJ closed form error", np.abs(sum(w*Rtrace(et,u) for u,w in zip(gl_u,gl_w)) - JJ[i0]).max())
# A field: A_eta = expm(i eta.J); use eigen decomposition of eta.J per point (vectorised)
H = sum(e[...,None,None]*Jc for e,Jc in zip(E,J))
w_, V = np.linalg.eigh(H)
A = np.einsum('...ij,...j,...kj->...ik', V, np.exp(1j*w_), V.conj())
dc = 2*np.pi/(L*h); kk = np.fft.fftfreq(L, d=1.0/L); cg = kk*dc
Cs = np.meshgrid(cg,cg,cg, indexing='ij')
F = np.fft.ifftshift(ghat[...,None,None]*A, axes=(0,1,2))
Nc = np.fft.fftn(F, axes=(0,1,2))*h**3
def direct(word):
    Y = Nc
    for a in reversed(word):
        Y = np.einsum('ij,...jk->...ik', J[a], Y) - Cs[a][...,None,None]*Y
    return dc**3*(np.abs(Y)**2).sum()/d
Jf = [np.broadcast_to(Jc,(L,L,L,d,d)) for Jc in J]
mm_ = lambda X,Y: np.einsum('...ij,...jk->...ik', X, Y)
def omJJ(a):
    return sum(((1.0 if a==b else 0.0)-JJ[...,a,b])[...,None,None]*Jf[b] for b in range(3))
def deriv(X,a):
    # spectral derivative is exact for this smooth, decaying field on the grid
    k = 2*np.pi*np.fft.fftfreq(L, d=h)
    shape=[1]*X.ndim; shape[a]=L
    return np.fft.ifft(np.fft.fft(X,axis=a)*(1j*k).reshape(shape),axis=a)
Phi0 = ghat[...,None,None]*np.broadcast_to(np.eye(d),(L,L,L,d,d))
def step(Phi,a):
    return mm_(Jf[a],Phi)-mm_(Phi,Jf[a]) + mm_(Phi,omJJ(a)) + 1j*deriv(Phi,a)
def formula(word):
    Phi = Phi0
    for a in reversed(word): Phi = step(Phi,a)
    return (2*np.pi)**3*h**3*(np.abs(Phi)**2).sum()/d
for word in [(),(2,),(0,),(0,2),(2,2),(1,0),(0,1,2)]:
    print(f"word {word}: direct {direct(word):.6f}  map {formula(word):.6f}")
