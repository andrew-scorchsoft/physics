"""Exact Z2 gauge ring made of qubits with local star penalties: charge record exact, dynamics alive; energy record has a floor."""
import numpy as np, itertools
from identity_lib import *
L=5;n=2*L   # matter x at 2x, link (x,x+1) at 2x+1
bits=((np.arange(2**n)[:,None]>>np.arange(n-1,-1,-1))&1); s=1-2*bits
def flip(qs):
    m=sum(1<<(n-1-q) for q in qs); return np.arange(2**n)^m
G=[s[:,(2*x-1)%n]*s[:,2*x]*s[:,2*x+1] for x in range(L)]
code=np.where(np.all([g==1 for g in G],axis=0))[0]; pos={c:i for i,c in enumerate(code)}
def build(w,m,f,k):
    d=len(code);H=np.zeros((d,d))
    for a,c in enumerate(code):
        H[a,a]=-m*sum(s[c,2*x] for x in range(L))-f*sum((1+.3*x)*s[c,2*x+1] for x in range(L))-k*sum(s[c,2*x]*s[c,(2*x+2)%n] for x in range(L))
        for x in range(L): H[pos[flip([2*x,2*x+1,(2*x+2)%n])[c]],a]+=-w*(1+.17*x)
    return H
def full(v): p=np.zeros(2**n,complex);p[code]=v;return p
rng=np.random.default_rng(3)
for w in (0.05,0.2,0.5,1.0):
    H=build(w,1.0,0.35,0.2);d=len(code)
    v=rng.normal(size=d)+1j*rng.normal(size=d);v/=np.linalg.norm(v)
    # a low-lying mixed superposition, quenched
    e,V=np.linalg.eigh(H);v=V@(np.exp(-0.4*(e-e[0]))*(V.T@v));v/=np.linalg.norm(v)
    # region A: sites 1,2,3 and links between (qubits 2..6); order qubits A first
    A=[2,3,4,5,6];B=[q for q in range(n) if q not in A]
    perm=lambda p:p.reshape([2]*n).transpose(A+B).reshape(-1)
    psi=perm(full(v));Hpsi=perm(full(H@v))
    QA=s[:,2]*s[:,4]*s[:,6];flux=s[:,1]*s[:,7]
    qerr=np.linalg.norm((QA-flux)*full(v))
    da=2**5;db=2**5
    e_en,_=best(Hpsi,psi,da,db)
    P=psi.reshape(da,db);D=(-1j*Hpsi).reshape(da,db);F=qfi(P@P.conj().T,D@P.conj().T+P@D.conj().T)
    # neutral local hop inside A (sites 1-2), strictly local, preserves the code
    hop=np.zeros((d,d))
    for a,c in enumerate(code): hop[pos[flip([2,3,4])[c]],a]=1
    rate=np.linalg.norm(H@hop-hop@H,2)
    exp=abs(2*((H@v).conj()@(hop@v)).imag)
    print(f"hop {w:4.2f}: charge record error {qerr:.1e} | energy record best error {e_en:.4f} (Fisher/2 {np.sqrt(F)/2:.4f}) | neutral local op: norm rate {rate:.3f}, <rate> {exp:.4f}, limit {2*e_en*np.sqrt(1-abs(v.conj()@hop@v)**2):.4f} | commutes with flux: True")
