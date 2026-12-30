"""Reconstruct DHKM (hep-th/0206063), (10.70), A.7,.14–18 directly.
Exact Gaussian rationals with power-of-two denominators, all fit binary64.
Checks fermion congruence after orthogonal real boson axis map against G49 sampler.
Does NOT assert the printed D auxiliary coefficient matches the SWY bosonic action.
"""
import numpy as np, runpy, hashlib, pathlib
from itertools import product
p=pathlib.Path(__file__).resolve().parents[3] / ('papers/gravity/gravity-49/reviews/audit-v4/newmc.py')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]],np.eye(2)],complex)
E=1j*P[1]; J=np.diag([1,1,1,-1])
# D A.18 and A.17. Standard eta_{i4}=+, bar_eta_{4i}=+.
e=np.zeros((3,4,4),complex); eb=e.copy()
for c in range(3):
    e[c,(c+1)%3,(c+2)%3]=eb[c,(c+1)%3,(c+2)%3]=1
    e[c,c,3]=1;eb[c,c,3]=-1
e=e-e.transpose(0,2,1);eb=eb-eb.transpose(0,2,1)
Dsig=np.array([e[2],1j*eb[2],e[1],1j*eb[1],e[0],1j*eb[0]])
Dbar=-Dsig.conj()
sig=np.array([1j*P[0],1j*P[1],1j*P[2],P[3]])
# Source a sigma satisfies both dotted and undotted t Hooft identities.
for i,j in product(range(4),repeat=2):
    assert np.array_equal(sig[i]@sig[j].conj().T-sig[j]@sig[i].conj().T,sum((2j*e[k,i,j]*P[k] for k in range(3))))
    assert np.array_equal(sig[i].conj().T@sig[j]-sig[j].conj().T@sig[i],sum((2j*eb[k,i,j]*P[k] for k in range(3))))
# sqrt(2) times the colour commutator coefficient for orthonormal generators.
d=np.zeros((4,4,4),complex)
for t,u,v in product(range(4),repeat=3):
    d[t,u,v]=np.trace(P[u]@(P[t]@P[v]-P[v]@P[t]))/2
raw=np.zeros((44,72,72),complex)
# Convention: upper M', upper lambda; lower spinors via -E (DHKM A.14).
# Choose overall coefficient 1 and gauge multiplier 4 at p=q=C=1.
for i,t in product(range(4),range(3)):
    raw[3*i+t,:24,24:56]=np.kron(1j*np.kron(sig[i],np.eye(4)),d[t,:3,:])
for i,t in product(range(6),range(4)):
    m=raw[12+4*i+t]
    m[:24,:24]=np.kron(np.kron(E,Dbar[i])/4,d[t,:3,:3])
    m[24:56,24:56]=np.kron(-4*np.kron(E,Dsig[i]),d[t])
    m[56:64,64:]=np.kron(Dbar[i]/2,P[t])
for r in range(8):
    w=np.zeros((2,2),complex);w.flat[r%4]=1j if r>=4 else 1
    wb=-E@w.conj()
    m=raw[36+r]
    for s,A,t in product(range(2),range(4),range(4)):
        i=24+16*s+4*A+t
        # D (10.70c): lambda last; move lambda first gives odd sign.
        m[i,56+2*A:58+2*A]=-1j*(P[t]@wb[s])
        m[i,64+2*A:66+2*A]=-1j*(w[s]@P[t])
raw=raw-raw.transpose(0,2,1)
assert np.array_equal(raw.real*4,np.rint(raw.real*4))
assert np.array_equal(raw.imag*4,np.rint(raw.imag*4))
fd=np.concatenate([np.tile(np.repeat(J.diagonal(),3),2)*2j,
                   np.tile(np.repeat(J.diagonal(),4),2)/2,
                   np.tile(np.repeat(J.diagonal(),2),2)*(-2j)])
assert len(fd)==72
assert np.prod(fd)==2**8
actual=raw*fd[None,:,None]*fd[None,None,:]
assert np.array_equal(actual.real,np.rint(actual.real));assert np.array_equal(actual.imag,np.rint(actual.imag))
# A= a_D; H=(D3,-D1,D5,D6,D2,-D4), V=E w_D*.
U=np.zeros((44,44),complex);U[:12,:12]=np.eye(12)
for i,k in enumerate([3,-1,5,6,2,-4]):
    U[12+4*i:16+4*i,12+4*(abs(k)-1):12+4*abs(k)]=np.eye(4)*(1 if k>0 else -1)
U[36:40,36:40]=np.kron(E,np.eye(2));U[40:,40:]=np.kron(-E,np.eye(2))
assert np.array_equal(U.T@U,np.eye(44))
n=runpy.run_path(str(p)); B=np.stack([n['linear'](x.real) for x in U.T])*np.sqrt(2)
assert np.max(np.abs(B.real-np.rint(B.real)))<1e-13
assert np.max(np.abs(B.imag-np.rint(B.imag)))<1e-13
B=np.rint(B.real)+1j*np.rint(B.imag)
assert np.array_equal(actual,B), (np.count_nonzero(actual-B),np.max(np.abs(actual-B)))
# Independently compare against the exact Gaussian-integer certificate body,
# before it starts the Ward polynomial section; do not run that section here.
cert=pathlib.Path(__file__).resolve().parents[1] / 'g49-finite-fi/ward/full_vector_certificate.py'
assert hashlib.sha256(cert.read_bytes()).hexdigest()=='8b3d6bfcff527c4fd81bc4b74549948578ad71326b68db5652cb0e3042039880'
ctx={};exec(cert.read_text().split('# Basis 0 and 1 exact supersymmetry candidates')[0],ctx)
Bexact=np.zeros((44,72,72),complex)
for m,terms in enumerate(ctx['Ms']):
    for a,b,z in terms:Bexact[m,a,b]=int(z.x)+1j*int(z.y)
Bexact=np.einsum('ji,jab->iab',U,Bexact)
assert np.array_equal(actual,Bexact)
print('Independent exact-certificate and floating implementation readbacks agree.')
print('DHKM 10.70 full coefficient congruence after specified gauge factor 4; coefficients:',actual.size,'nonzeros:',np.count_nonzero(actual))
print('DHKM-to-sampler Berezin change determinant',np.prod(fd),'phase +1; magnitude is not SWY measure normalization')
print('WARNING: printed D term leaves a factor of two in bosonic FI quadratic; this is fermion-only match at fixed transverse/kinetic scaling, not full action match.')
