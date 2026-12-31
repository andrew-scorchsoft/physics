"""Independent radial supertrace check for homogeneous coalesced AMO low block."""
import numpy as np
import itertools
from scipy.special import beta
from math import factorial, pi
sigmas=[np.eye(2,dtype=complex),-1j*np.array([[0,1],[1,0]]),-1j*np.array([[0,-1j],[1j,0]]),-1j*np.diag([1,-1])]
perms=list(itertools.permutations(range(4)))
def sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def radial_coeffs(k,w):
    w=np.asarray(w,dtype=complex); w=w/np.linalg.norm(w)
    n=2*k
    W=np.outer(w,w.conj()); P=np.eye(n)-W; Z=np.zeros((n,n),complex)
    P0=np.block([[W,Z],[Z,Z]]); P1=np.block([[P,Z],[Z,P]])
    G=np.diag(np.r_[np.ones(n),-np.ones(n)])
    D=[]
    for s in sigmas:
        B=np.kron(np.eye(k),s)@P
        D.append(np.block([[Z,B],[B.conj().T,Z]]))
    pieces=[P0,P1]; C=np.zeros(5,complex)
    for bits in itertools.product((0,1),repeat=4):
        mm=sum(bits)
        for p in perms:
            R=G.copy().astype(complex)
            for j in range(4):
                R=R@pieces[bits[j]]@D[p[j]]
            C[mm]+=sign(p)*np.trace(R)
    assert np.max(np.abs(C.imag))<1e-8
    # Exterior products of four odd internal matrices add (-1)^6=+1; i^4=1.
    C=C.real/4 # cyclic Duhamel simplex
    rho=w.reshape(k,2).T@w.reshape(k,2).conj()
    p2=sum(abs(np.trace(rho@(1j*s)))**2 for s in sigmas[1:])
    # ∫r^3 dr exp(-t r²)=1/(2t²), S3 area 2π²; ch normalization -1/(4π²).
    assert np.max(np.abs(C[:3]))<1e-8, C
    # for all massive m=4 simplex weight 1/6; m=3 t²/2
    result=-.25*(C[3]*beta(1,1)/2+C[4]/6)
    return C,p2,result
for k,w in [(1,[1,0]),(2,[1,0,1,0]),(2,[1,0,0,1]),(2,[2,0,0,1]),(3,[1,0,0,1,1,1]),(4,[1,1j,2,0,1j,3,4,1])]:
    C,p2,res=radial_coeffs(k,w)
    print(k,'C=',np.round(C,8),'bloch²=',round(p2,8),'integral=',round(res,8),'expected=',round(k-p2/2,8))
    assert abs(res-(k-p2/2))<1e-9
print("All radial Duhamel coefficients and charge integrals matched.")

# Exact integer polynomial certification for k=2, w=(1,0,0,t)/sqrt(1+t²).
# Every numerator matrix factor has degree <=2 in t. Four projectors and four
# derivative matrices therefore yield a numerator polynomial of degree <=16.
# Test 17 distinct integers; no numerical approximation enters these checks.
def mul(A,B):
    ar,ai=A; br,bi=B
    return ar@br-ai@bi, ar@bi+ai@br
def pair(A):
    return np.asarray(A.real,dtype=np.int64),np.asarray(A.imag,dtype=np.int64)
def integer_coeffs(t):
    d=1+t*t; w=np.array([1,0,0,t],dtype=np.int64)
    W=np.outer(w,w); P=d*np.eye(4,dtype=np.int64)-W; Z=np.zeros((4,4),dtype=np.int64)
    pieces=[pair(np.block([[W,Z],[Z,Z]])),pair(np.block([[P,Z],[Z,P]]))]
    G=pair(np.diag([1,1,1,1,-1,-1,-1,-1]))
    D=[]
    for sig in sigmas:
        B=np.kron(np.eye(2,dtype=int),sig)@P
        D.append(pair(np.block([[Z,B],[B.conj().T,Z]])))
    C=[0]*5
    for bits in itertools.product((0,1),repeat=4):
        for p in perms:
            R=G
            for j in range(4): R=mul(mul(R,pieces[bits[j]]),D[p[j]])
            assert np.trace(R[1])==0
            C[sum(bits)]+=sign(p)*int(np.trace(R[0]))
    # C = four times Duhamel coefficient, times d**8
    expected=[0,0,0,4*(-12*d**8+8*(1-t*t)**2*d**6),4*(-12*d**8-12*(1-t*t)**2*d**6)]
    assert C==expected,(t,C,expected)
for t in range(-8,9): integer_coeffs(t)
print("17-point exact Gaussian-integer polynomial identity for k=2: PASS.")
