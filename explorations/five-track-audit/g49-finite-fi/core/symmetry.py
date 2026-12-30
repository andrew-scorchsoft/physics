"""Separate numerical check of symmetry and symbolic reduction against the pinned sampler."""
import numpy as np
from pathlib import Path
import hashlib
R=Path(Path(__file__).resolve().parents[4])
source=(R/'papers/gravity/gravity-49/reviews/audit-v4/newmc.py').read_bytes()
assert hashlib.sha256(source).hexdigest()=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
ns={}
exec(source.decode().split('eye = np.eye(44)')[0],ns)
exec('def pf(M):'+source.decode().split('def pf(M):')[1].split('def get(')[0],ns)
T=ns['T']
rng=np.random.default_rng(1834)
dag=lambda x:x.conj().T
def su():
    a,b=rng.normal(size=2)+1j*rng.normal(size=2)
    return np.array([[a,b],[-b.conjugate(),a.conjugate()]])/np.hypot(abs(a),abs(b))
def matrices(x):
    a,h,w=ns['split'](x)
    return (np.einsum('at,tij->aij',a,T[:3]),np.einsum('at,tij->aij',h,T),w)
def pack(A,H,w):
    return np.r_[np.einsum('aij,tji->at',A,T[:3]).real.ravel(),np.einsum('aij,tji->at',H,T).real.ravel(),w.real.ravel(),w.imag.ravel()]
def act(U,V,G,x):
    A,H,w=matrices(x)
    # U,V are undotted and dotted SU2, G is U2 colour
    O=np.einsum('mij,nik,kj->mn',ns['sig'].conj(),U@ns['sig'],V.T)/2
    assert np.max(abs(O.imag))<1e-12
    return pack(G@np.einsum('mn,nij->mij',O.real,A)@dag(G),G@H@dag(G),V@w@G.T)
from scipy.linalg import block_diag
def repr72(U,V,G):
    Q=np.einsum('tij,sji->ts',dag(G)@T@G,T)
    return block_diag(np.kron(np.kron(U,np.eye(4)),Q[:3,:3]),np.kron(np.kron(V,np.eye(4)),Q),
                      np.kron(np.eye(4),G),np.kron(np.eye(4),G.conj()))
U,V,G=su(),su(),np.exp(0.29j)*su()
P=repr72(U,V,G)
lin=ns['linear']
err=max(np.max(abs(P@lin(x)@P.T-lin(act(U,V,G,x)))) for x in np.eye(44))
print('44 directions, max symmetry error',err,'det',np.linalg.det(P))
assert err<2e-13 and abs(np.linalg.det(P)-1)<2e-13
errs=[]
for i in range(20):
    U,V,G=su(),su(),np.exp(1j*rng.normal())*su()
    v=i/12
    z=0.4+abs(rng.normal())
    t=np.sqrt(z+v*v)
    X=np.array([[0,v],[t,0]])
    A=np.zeros((4,2,2),complex)
    A[2]=(X-X.T)/(2j)
    A[3]=(X+X.T)/2
    w=np.array([[np.sqrt(2*z),0],[0.,0.]])
    h=rng.normal(size=(6,4))
    H=np.einsum('at,tij->aij',h,T)
    x=act(U,V,G,pack(A,H,w))
    expected=z*np.einsum('i,cij,j->c',V[:,0].conjugate(),T[:3]*np.sqrt(2),V[:,0])
    M=4*ns['quad'](x)[:24].view(complex).real.reshape(3,4)
    assert np.max(abs(M[:,:3]))<1e-12 and np.max(abs(M[:,3]-np.sqrt(2)*expected))<1e-12
    F=lin(x)
    F[24:56,24:56]=0
    exact=(-16*np.sqrt(2)*z**3*t**2)**4*np.sum(h[:,2]**2)**2
    errs.append(abs(ns['pf'](F)/exact-1))
print('20 angular checks, including bolt, max relative Pf error',max(errs))
assert max(errs)<1e-10
